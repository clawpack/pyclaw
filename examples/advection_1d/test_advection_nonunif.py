from . import advection_1d_nonunif
from clawpack.pyclaw.util import broadcast_from_rank0
import numpy as np
from clawpack.pyclaw.util import check_diff
import os

thisdir = os.path.dirname(__file__)
path_expected_sols = os.path.join(thisdir,'expected_sols.npy')
expected_sols_dict = np.load(path_expected_sols,allow_pickle=True).item()

def error(test_name,**kwargs):
    assert test_name in expected_sols_dict.keys(), f"Test name {test_name} not found in {path_expected_sols}"
    """
    Compute L1 norm of difference between test and expected
    solutions in the physical domain.
    """

    claw = advection_1d_nonunif.setup(outdir=None,**kwargs)
    claw.run()
    qtest = claw.frames[claw.num_output_times].state.get_q_global()
    if qtest is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)
    qtest = qtest.reshape([-1])

    qexpected = expected_sols_dict[test_name]

    # Nodes of the global grid (under PetClaw, state.grid is only the local part)
    from clawpack import pyclaw
    patch = claw.solution.domain.patch
    x = pyclaw.Dimension(patch.lower_global[0], patch.upper_global[0],
                         patch.num_cells_global[0], name='x')
    global_grid = pyclaw.geometry.Grid(x)
    global_grid.mapc2p = advection_1d_nonunif.mapc2p_nonunif
    physical_nodes = global_grid.p_nodes
    dx=claw.solution.domain.grid.delta[0]
    comp_nodes = global_grid.c_nodes
    jac_mapc2p = np.diff(physical_nodes)/np.diff(comp_nodes)
    return broadcast_from_rank0(np.sum(abs(dx*jac_mapc2p*(qtest-qexpected))))

class TestAdvectionNonUnif1D:
    def test_python_classic(self, use_petsc):
        err = error(test_name="python_classic",kernel_language='Python',solver_type='classic', use_petsc=use_petsc)
        assert err<1e-6

    def test_fortran_classic(self, use_petsc):
        err = error(test_name="fortran_classic",kernel_language='Fortran',solver_type='classic', use_petsc=use_petsc)
        assert err<1e-6
