#!/usr/bin/env python
# encoding: utf-8
r"""
Test suite for forestclaw.fileio (ASCII output with ForestClaw patch headers)
"""

import os

import numpy

from clawpack.forestclaw import geometry
from clawpack.pyclaw import geometry as pyclaw_geometry
from clawpack.pyclaw.solution import Solution
from clawpack.pyclaw.state import State


def _forestclaw_solution():
    x = geometry.Dimension(0.0, 1.0, 100, name='x')
    patch = geometry.Patch(x)

    # Test specific extensions to Patch
    patch.block_number = 2
    patch.mpi_rank = 3

    state = State(patch, 1)
    state.q = numpy.linspace(0.0, 1.0, x.num_cells).reshape((1, x.num_cells))
    return Solution(state, geometry.Domain(patch))


def test_forestclaw_input(tmp_path):
    """Write and read back a ForestClaw ASCII file"""

    sol = _forestclaw_solution()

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


def test_forestclaw_format_recorded(tmp_path):
    """The fort.t file names the forestclaw format, so reading without
    specifying a format uses the ForestClaw patch headers."""

    _forestclaw_solution().write(0, path=str(tmp_path),
                                 file_format='forestclaw')

    with open(os.path.join(str(tmp_path), 'fort.t0000')) as f:
        file_format_line = f.readlines()[-1]
    assert file_format_line.split() == ['forestclaw', 'file_format']

    read_sol = Solution(0, path=str(tmp_path))
    assert read_sol.states[0].patch.block_number == 2
    assert read_sol.states[0].patch.mpi_rank == 3


def test_pyclaw_ascii_unaffected(tmp_path):
    """ForestClaw I/O must not change the standard PyClaw ASCII format."""

    forestclaw_path = tmp_path / 'forestclaw'
    ascii_path = tmp_path / 'ascii'
    forestclaw_path.mkdir()
    ascii_path.mkdir()

    sol = _forestclaw_solution()
    sol.write(0, path=str(forestclaw_path), file_format='forestclaw')
    Solution(0, path=str(forestclaw_path), file_format='forestclaw')

    # A plain PyClaw patch has no block_number or mpi_rank
    x = pyclaw_geometry.Dimension(0.0, 1.0, 10, name='x')
    state = State(pyclaw_geometry.Patch(x), 1)
    state.q = numpy.linspace(0.0, 1.0, x.num_cells).reshape((1, x.num_cells))
    ascii_sol = Solution(state, pyclaw_geometry.Domain(state.patch))
    ascii_sol.write(0, path=str(ascii_path), file_format='ascii')

    with open(os.path.join(str(ascii_path), 'fort.q0000')) as f:
        header = f.read()
    assert 'block_number' not in header
    assert 'mpi_rank' not in header

    read_sol = Solution(0, path=str(ascii_path), file_format='ascii')
    assert not isinstance(read_sol.states[0].patch, geometry.Patch)
    numpy.testing.assert_allclose(read_sol.states[0].q, state.q, rtol=1e-7)


def test_read_forestclaw_fortran_output(tmp_path):
    """Read a 2D frame laid out as ForestClaw's Fortran output routines write
    it (fclaw2d_clawpatch46_output_ascii.f): fort.t has only five lines, so
    the format must come from the caller."""

    mx, my, meqn = 3, 2, 2
    xlow, ylow, dx, dy = -1.0, 0.5, 0.25, 0.125
    q = numpy.arange(meqn * mx * my, dtype=float).reshape((meqn, mx, my))

    with open(os.path.join(str(tmp_path), 'fort.t0000'), 'w') as f:
        f.write("    0.15000000000000000000E+01    time\n")
        f.write("%5i                 meqn\n" % meqn)
        f.write("%5i                 ngrids\n" % 1)
        f.write("%5i                 num_aux\n" % 0)
        f.write("%5i                 num_dim\n" % 2)

    with open(os.path.join(str(tmp_path), 'fort.q0000'), 'w') as f:
        f.write("%5i                 grid_number\n" % 7)
        f.write("%5i                 AMR_level\n" % 1)
        f.write("%5i                 block_number\n" % 4)
        f.write("%5i                 mpi_rank\n" % 5)
        f.write("%5i                 mx\n" % mx)
        f.write("%5i                 my\n" % my)
        f.write("%24.16E    xlow\n" % xlow)
        f.write("%24.16E    ylow\n" % ylow)
        f.write("%24.16E    dx\n" % dx)
        f.write("%24.16E    dy\n" % dy)
        f.write("\n")
        for j in range(my):
            for i in range(mx):
                f.write("".join("%26.16E" % q[m, i, j] for m in range(meqn))
                        + "\n")
            f.write("  \n")

    sol = Solution(0, path=str(tmp_path), file_format='forestclaw')

    assert sol.t == 1.5
    assert len(sol.states) == 1
    patch = sol.states[0].patch
    assert isinstance(patch, geometry.Patch)
    assert patch.patch_index == 7
    assert patch.level == 1
    assert patch.block_number == 4
    assert patch.mpi_rank == 5
    assert list(patch.num_cells_global) == [mx, my]
    numpy.testing.assert_allclose(patch.lower_global, [xlow, ylow])
    numpy.testing.assert_allclose(patch.delta, [dx, dy])
    numpy.testing.assert_array_equal(sol.states[0].q, q)
