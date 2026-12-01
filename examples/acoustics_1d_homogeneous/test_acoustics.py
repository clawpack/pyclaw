from . import acoustics_1d
from clawpack.pyclaw.util import broadcast_from_rank0
from clawpack.pyclaw.util import check_diff
import numpy as np

def error(**kwargs):
    """
    Compute difference between initial and final solutions.
    This should vanish due to the periodic boundary conditions
    """

    claw = acoustics_1d.setup(disable_output=True,**kwargs)
    claw.run()

    # tests are done across the entire domain of q normally
    q0 = claw.frames[0].state.get_q_global()
    qfinal = claw.frames[claw.num_output_times].state.get_q_global()
    if q0 is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)

    q0 = q0.reshape([-1])
    qfinal = qfinal.reshape([-1])
    dx = claw.solution.domain.grid.delta[0]
    diff = dx*np.sum(np.abs(qfinal-q0))
    return broadcast_from_rank0(diff)

class TestRegression:
    def test_python_classic(self, use_petsc):
        err = error(use_petsc=use_petsc,kernel_language='Python',solver_type='classic')
        assert abs(err-0.001981)<1e-5

    def test_fortran_classic(self, use_petsc):
        err = error(use_petsc=use_petsc,kernel_language='Fortran',solver_type='classic')
        assert abs(err-0.001981)<1e-5

    def test_sharpclaw(self, use_petsc):
        err = error(use_petsc=use_petsc,kernel_language='Fortran',solver_type='sharpclaw')
        assert abs(err-0.001540)<1e-5
        err = error(use_petsc=use_petsc,kernel_language='Fortran',solver_type='sharpclaw',weno_order=11)
        assert abs(err-0.000521)<1e-5
        err = error(use_petsc=use_petsc,kernel_language='Fortran',solver_type='sharpclaw',time_integrator='SSPLMMk3')
        assert abs(err-0.001545)<1e-5

class TestAccuracy:

    def test_python_classic(self, use_petsc):
        err = error(use_petsc=use_petsc,num_cells=2000,kernel_language='Python',solver_type='classic')
        assert abs(err)<1e-5

    def test_fortran_classic(self, use_petsc):
        err = error(use_petsc=use_petsc,num_cells=2000,kernel_language='Fortran',solver_type='classic')
        assert abs(err)<1e-5
        err = error(use_petsc=use_petsc,num_cells=4000,kernel_language='Fortran',solver_type='classic')
        assert abs(err)<2e-6

    def test_sharpclaw(self, use_petsc):
        err = error(use_petsc=use_petsc,num_cells=2000,kernel_language='Fortran',solver_type='sharpclaw')
        assert abs(err)<1e-8
        err = error(use_petsc=use_petsc,num_cells=2000,kernel_language='Fortran',solver_type='sharpclaw',weno_order=11)
        assert abs(err)<1e-8
        err = error(use_petsc=use_petsc,num_cells=2000,kernel_language='Fortran',solver_type='sharpclaw',time_integrator='SSPLMMk3')
        assert abs(err)<2e-8
