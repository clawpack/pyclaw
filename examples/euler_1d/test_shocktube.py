"Runs the shocktube test problem with the Python and Fortran HLL solvers."

def test_shocktube(use_petsc):
    "Shock tube test (Euler 1D)"
    import numpy as np
    import os
    from . import shocktube
    from clawpack.pyclaw.util import broadcast_from_rank0

    thisdir = os.path.dirname(__file__)

    claw = shocktube.setup(kernel_language='Python',outdir=os.path.join(thisdir,'./_output'),
                           use_petsc=use_petsc)
    claw.run()
    hllc = claw.solution.state.get_q_global()

    claw = shocktube.setup(kernel_language='Fortran',outdir=os.path.join(thisdir,'./_output'),
                           use_petsc=use_petsc)
    claw.run()
    hlle = claw.solution.state.get_q_global()

    if hllc is None:  # PetClaw on an MPI rank other than 0
        diff, test_err = broadcast_from_rank0(None)
    else:
        expected_density = np.loadtxt(os.path.join(thisdir,'shocktube_regression_density.txt'))
        test_density = hllc[0,:]
        diff, test_err = broadcast_from_rank0(
            (np.max(np.abs(hlle-hllc)), np.linalg.norm(expected_density-test_density)))

    # Differences of about 0.03 appear near the contact wave
    assert diff < 0.04
    assert test_err < 1.e-4

