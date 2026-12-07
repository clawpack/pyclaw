"""pytest configuration for PyClaw.

Tests that can also run with PetClaw take the ``use_petsc`` fixture and pass
it on to the example's ``setup`` function.  By default ``use_petsc`` is False,
so a plain ``pytest`` run uses PyClaw.

With the ``--petsc`` option, ``use_petsc`` is True and only the tests that
take the fixture are run.  This is meant to be run under MPI, for example::

    mpirun -n 4 python -m pytest --petsc

Run it from this directory.  To run a single file or directory, add
``--rootdir=.``; otherwise pytest takes that path as its root directory, does
not load this file, and rejects ``--petsc``.

In that mode every rank runs every selected test, so all ranks must make the
same collective calls (such as ``State.get_q_global``) in the same order.
``get_q_global`` returns the global array on rank 0 and None on the other
ranks.  The tests therefore use
``clawpack.pyclaw.util.get_q_global_all_ranks``, which returns the array on
every rank, and do the same computation on every rank with global quantities
(``patch.delta``, not the rank-local ``grid.delta``).  Then every rank makes
the same assertions, and an error in that computation is raised on every
rank.  If only rank 0 failed or raised, the ranks would get out of step and
the run would hang or abort.

Tests that write output under ``--petsc`` should write it to
``shared_tmp_path``, which is the same directory on every rank; PetClaw opens
its output files collectively, which fails if ranks pass different paths.

A test marked ``@pytest.mark.petsc_xfail(reason=...)`` is an expected failure
when run with ``--petsc``, and an ordinary test otherwise.  Only an
AssertionError counts as the expected failure.  The expected failure is
strict, so that the run fails once the test passes and the marker gets
removed.  Some of the differences from the serial results depend on how the
domain is split between ranks (see
https://github.com/clawpack/pyclaw/issues/781).  For those, give the rank
counts on which the test is known to fail, for example ``ranks=4`` (as in CI)
or ``ranks=(2, 4)``; with another number of ranks the expected failure is not
strict, so the test may pass or fail.
"""
import sys

import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--petsc", action="store_true", default=False,
        help="Run only the tests that support PetClaw, using PetClaw "
             "(use_petsc=True). Intended to be run under mpirun.")


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "petsc_xfail(reason, ranks=None): expected failure when run with "
        "--petsc; strict unless ranks is given and differs from the number "
        "of MPI ranks")
    if config.getoption("--petsc"):
        # Fail immediately, rather than in every test, if PETSc or MPI is
        # missing.  Importing mpi4py.MPI (not just mpi4py) loads the MPI
        # library, which broadcast_from_rank0 needs.
        import petsc4py  # noqa: F401
        from mpi4py import MPI
        config.pluginmanager.register(
            _ImmediateFailureReport(config, MPI.COMM_WORLD.Get_rank()),
            "petclaw-immediate-failure-report")


class _ImmediateFailureReport:
    """Under ``--petsc``, print each failure with its traceback right away.

    pytest normally prints tracebacks at the end of the run.  If a test fails
    on only some ranks, the ranks get out of step, the run usually hangs or is
    killed, and that summary is never printed.
    """

    def __init__(self, config, rank):
        self.config = config
        self.rank = rank

    def pytest_runtest_logreport(self, report):
        if not report.failed:
            return
        lines = ["", f"===== [rank {self.rank}] {report.nodeid} "
                     f"failed during {report.when} ====="]
        lines += [f"[rank {self.rank}] {line}"
                  for line in report.longreprtext.splitlines()]
        terminal = self.config.pluginmanager.get_plugin("terminalreporter")
        if terminal is None:
            # For example with "-p no:terminal".  Still report the failure.
            print("\n".join(lines), file=sys.stderr, flush=True)
            return
        for line in lines:
            terminal.write_line(line)
        terminal.flush()


def pytest_collection_modifyitems(config, items):
    if not config.getoption("--petsc"):
        return
    selected = [item for item in items
                if "use_petsc" in getattr(item, "fixturenames", ())]
    deselected = [item for item in items
                  if "use_petsc" not in getattr(item, "fixturenames", ())]
    if deselected:
        config.hook.pytest_deselected(items=deselected)
        items[:] = selected
    from mpi4py import MPI
    num_ranks = MPI.COMM_WORLD.Get_size()
    for item in items:
        marker = item.get_closest_marker("petsc_xfail")
        if marker is not None:
            reason, ranks = _petsc_xfail_args(*marker.args, **marker.kwargs)
            # raises=AssertionError: any other error (for example an
            # incompatible petsc4py) is still reported as a failure.
            item.add_marker(pytest.mark.xfail(
                strict=(ranks is None or num_ranks in ranks),
                raises=AssertionError, reason=reason))


def _petsc_xfail_args(reason, ranks=None):
    """Return the arguments of a ``petsc_xfail`` marker, with ``ranks`` as a
    tuple or None."""
    if isinstance(ranks, int):
        ranks = (ranks,)
    return reason, ranks


@pytest.fixture
def use_petsc(request):
    """True when pytest was run with ``--petsc``; False otherwise."""
    return request.config.getoption("--petsc")


@pytest.fixture
def shared_tmp_path(request, tmp_path):
    """A temporary directory (as a str) that is the same on every MPI rank.

    pytest's ``tmp_path`` is a different directory on each rank.  With
    ``--petsc`` this is the ``tmp_path`` of rank 0, sent to all ranks; this
    assumes that all ranks see the same file system.  Without ``--petsc`` it
    is ``str(tmp_path)``.
    """
    if not request.config.getoption("--petsc"):
        return str(tmp_path)
    from mpi4py import MPI
    return MPI.COMM_WORLD.bcast(str(tmp_path), root=0)


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    # Keep the report of the call phase, so that _require_petclaw can check
    # in its teardown whether the test body ran to completion.
    outcome = yield
    report = outcome.get_result()
    if report.when == "call":
        item._petclaw_call_report = report


@pytest.fixture(autouse=True)
def _require_petclaw(request, monkeypatch):
    """With ``--petsc``, fail any test that passed without creating a PetClaw
    State.

    This catches examples whose ``setup`` accepts ``use_petsc`` but still
    builds a PyClaw problem, which would otherwise pass while testing only
    PyClaw on every rank.  Tests that were skipped, failed or xfailed are
    left alone, so that their outcome is reported without an extra error.
    """
    if not request.config.getoption("--petsc"):
        yield
        return
    from clawpack.petclaw.state import State
    created = []
    original_init = State.__init__

    def counting_init(self, *args, **kwargs):
        created.append(True)
        original_init(self, *args, **kwargs)

    monkeypatch.setattr(State, "__init__", counting_init)
    yield
    report = getattr(request.node, "_petclaw_call_report", None)
    if report is None or not report.passed:
        return
    if not created:
        pytest.fail("This test ran with --petsc but created no PetClaw State; "
                    "the example's setup probably ignores use_petsc.")
