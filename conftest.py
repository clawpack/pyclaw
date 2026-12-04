"""pytest configuration for PyClaw.

Tests that can also run with PetClaw take the ``use_petsc`` fixture and pass
it on to the example's ``setup`` function.  By default ``use_petsc`` is False,
so a plain ``pytest`` run uses PyClaw.

With the ``--petsc`` option, ``use_petsc`` is True and only the tests that
take the fixture are run.  This is meant to be run under MPI, for example::

    mpirun -n 4 python -m pytest --petsc

In that mode every rank runs every selected test, so all ranks must make the
same collective calls (such as ``State.get_q_global``) in the same order.
``get_q_global`` returns the global array on rank 0 and None on the other
ranks.  The tests therefore compute their error on rank 0 and pass it through
``clawpack.pyclaw.util.broadcast_from_rank0``, so that every rank makes the
same assertions; otherwise a failure on rank 0 alone (for example inside a
loop over several runs) would leave the ranks out of step.

A test marked ``@pytest.mark.petsc_xfail(reason=...)`` is a strict expected
failure when run with ``--petsc``, and an ordinary test otherwise.  Only an
AssertionError counts as the expected failure.  Because it is strict, the run
fails once the test passes, so the marker gets removed.

The current ``petsc_xfail`` markers assume 4 ranks, as in CI.  Some of the
differences from the serial results occur only when the domain is split in x
(see https://github.com/clawpack/pyclaw/issues/781), so with another number
of ranks some marked tests pass, and strict mode reports them as failures.
"""
import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--petsc", action="store_true", default=False,
        help="Run only the tests that support PetClaw, using PetClaw "
             "(use_petsc=True). Intended to be run under mpirun.")


def pytest_configure(config):
    config.addinivalue_line(
        "markers",
        "petsc_xfail(reason): strict expected failure when run with --petsc")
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
        terminal = self.config.pluginmanager.get_plugin("terminalreporter")
        terminal.write_line("")
        terminal.write_line(f"===== [rank {self.rank}] {report.nodeid} "
                            f"failed during {report.when} =====")
        for line in report.longreprtext.splitlines():
            terminal.write_line(f"[rank {self.rank}] {line}")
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
    for item in items:
        marker = item.get_closest_marker("petsc_xfail")
        if marker is not None:
            # raises=AssertionError: any other error (for example an
            # incompatible petsc4py) is still reported as a failure.
            item.add_marker(pytest.mark.xfail(
                strict=True, raises=AssertionError,
                reason=marker.kwargs["reason"]))


@pytest.fixture
def use_petsc(request):
    """True when pytest was run with ``--petsc``; False otherwise."""
    return request.config.getoption("--petsc")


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
