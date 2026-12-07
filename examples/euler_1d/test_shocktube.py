"Runs the shocktube test problem with the Python and Fortran HLL solvers."

def test_shocktube(use_petsc):
    "Shock tube test (Euler 1D)"
    import numpy as np
    import os
    from . import shocktube
    from clawpack.pyclaw.util import get_q_global_all_ranks

    thisdir = os.path.dirname(__file__)

    claw = shocktube.setup(kernel_language='Python',outdir=os.path.join(thisdir,'./_output'),
                           use_petsc=use_petsc)
    claw.run()
    hllc = get_q_global_all_ranks(claw.solution.state)

    claw = shocktube.setup(kernel_language='Fortran',outdir=os.path.join(thisdir,'./_output'),
                           use_petsc=use_petsc)
    claw.run()
    hlle = get_q_global_all_ranks(claw.solution.state)

    # Differences of about 0.03 appear near the contact wave
    assert np.max(np.abs(hlle-hllc)) < 0.04

    expected_density = np.loadtxt(os.path.join(thisdir,'shocktube_regression_density.txt'))
    test_density = hllc[0,:]
    test_err = np.linalg.norm(expected_density-test_density)
    assert test_err < 1.e-4

