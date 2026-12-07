from . import advection_annulus
from clawpack.pyclaw.util import get_q_global_all_ranks, get_aux_global_all_ranks
import numpy as np
import os

thisdir = os.path.dirname(__file__)
path_expected_sols = os.path.join(thisdir,'expected_sols.npy')
expected_sols_dict = np.load(path_expected_sols,allow_pickle=True).item()

def error(test_name,**kwargs):
    """
    Compute difference between test and expected solutions.
    Using L1 norm over the physical domain.
    """
    assert test_name in expected_sols_dict.keys(), f"Test name {test_name} not found in {path_expected_sols}"
    claw = advection_annulus.setup(outdir=None,**kwargs)
    claw.run()
    qtest = get_q_global_all_ranks(claw.frames[claw.num_output_times].state)
    aux = get_aux_global_all_ranks(claw.frames[0].state)
    qtest = qtest.reshape([-1])
    dx = claw.solution.domain.patch.delta[0]
    dy = claw.solution.domain.patch.delta[1]
    relative_area = aux[2].reshape([-1])
    area = relative_area*dx*dy

    qexpected = expected_sols_dict[test_name]
    diff_L1 = np.sum(abs(area*(qtest-qexpected)))
    return diff_L1

class TestAdvectionAnnulus2D:

    def test_classic(self, use_petsc):
        err = error(test_name='classic', solver_type='classic', use_petsc=use_petsc)
        assert err<1e-6
