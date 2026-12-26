"""Tests for the Python limiters in clawpack.pyclaw.limiters.tvd."""
import numpy as np
import pytest

from clawpack.pyclaw.limiters import tvd


def test_superbee_limiter_formula():
    """superbee_limiter is phi(r) = max(0, min(1, 2r), min(2, r)).

    This is Roe's superbee limiter (P. L. Roe, Lect. Appl. Math. 22:163-193,
    1985; see also Sweby, SIAM J. Numer. Anal. 21:995-1011, 1984) and the
    formula in classic/philim.f90.
    """
    r = np.array([-3.0, -1.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 10.0])
    expected = np.maximum(0.0, np.maximum(np.minimum(1.0, 2.0*r),
                                          np.minimum(2.0, r)))
    phi = tvd.superbee_limiter(r, np.zeros_like(r))
    np.testing.assert_array_equal(phi, expected)
    # Values on the branch min(2, r), which an earlier version returned as 1.
    np.testing.assert_array_equal(tvd.superbee_limiter(np.array([1.5, 3.0]),
                                                       np.zeros(2)),
                                  [1.5, 2.0])


def _advection_superbee(kernel_language):
    from examples.advection_1d import advection_1d
    claw = advection_1d.setup(nx=100, kernel_language=kernel_language,
                              outdir=None)
    claw.solver.limiters = tvd.superbee
    claw.tfinal = 0.5
    claw.verbosity = 0
    claw.run()
    return claw.frames[-1].q[0, :].copy()


def test_superbee_python_matches_fortran():
    """The Python and Fortran classic kernels agree with the superbee limiter."""
    pytest.importorskip("clawpack.pyclaw.classic.classic1")
    q_py = _advection_superbee('Python')
    q_f = _advection_superbee('Fortran')
    np.testing.assert_allclose(q_py, q_f, rtol=0, atol=1e-12)
