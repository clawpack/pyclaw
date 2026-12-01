#!/usr/bin/env python
# encoding: utf-8
r"""
Test suite for forestclaw.fileio (ASCII output with ForestClaw patch headers)
"""

import numpy
import pytest

from clawpack.forestclaw import geometry
from clawpack.pyclaw.fileio import ascii as pyclaw_ascii
from clawpack.pyclaw.solution import Solution
from clawpack.pyclaw.state import State


@pytest.fixture
def restore_pyclaw_ascii(monkeypatch):
    """Undo the patch-header replacement done by importing forestclaw.fileio.

    Importing ``clawpack.forestclaw.fileio`` replaces ``read_patch_header``
    and ``write_patch_header`` in ``clawpack.pyclaw.fileio.ascii`` for the
    rest of the process.  Registering the current functions with
    ``monkeypatch`` restores them after this test, so that later tests in the
    same pytest run still use the standard PyClaw ASCII format.
    """
    for name in ('read_patch_header', 'write_patch_header'):
        monkeypatch.setattr(pyclaw_ascii, name, getattr(pyclaw_ascii, name))


def test_forestclaw_input(tmp_path, restore_pyclaw_ascii):
    """Write and read back a ForestClaw ASCII file"""

    # Create test solution
    x = geometry.Dimension(0.0, 1.0, 100, name='x')
    patch = geometry.Patch(x)

    # Test specific extensions to Patch
    patch.block_number = 2
    patch.mpi_rank = 3

    state = State(patch, 1)
    state.q = numpy.linspace(0.0, 1.0, x.num_cells).reshape((1, x.num_cells))
    sol = Solution(state, geometry.Domain(patch))

    sol.write(0, path=str(tmp_path), file_format='forestclaw')
    read_sol = Solution(0, path=str(tmp_path), file_format='forestclaw')

    assert read_sol.t == sol.t
    assert len(read_sol.states) == 1

    read_patch = read_sol.states[0].patch
    assert isinstance(read_patch, geometry.Patch)
    assert read_patch.block_number == 2
    assert read_patch.mpi_rank == 3
    assert read_patch.num_cells_global == sol.states[0].patch.num_cells_global
    numpy.testing.assert_allclose(read_patch.lower_global,
                                  sol.states[0].patch.lower_global)
    numpy.testing.assert_allclose(read_patch.delta, sol.states[0].patch.delta)

    numpy.testing.assert_allclose(read_sol.states[0].q, sol.states[0].q,
                                  rtol=1e-7)
