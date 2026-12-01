from . import advection_2d
from clawpack.pyclaw.util import broadcast_from_rank0
import numpy as np
import os

thisdir = os.path.dirname(__file__)
path_expected_sols = os.path.join(thisdir,'expected_sols.npy')
expected_sols_dict = np.load(path_expected_sols,allow_pickle=True).item()

def error(test_name,**kwargs):
    claw = advection_2d.setup(outdir=None,**kwargs)
    claw.run()
    qtest = claw.frames[claw.num_output_times].state.get_q_global()
    if qtest is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)
    qtest = qtest.reshape([-1])
    dx = claw.solution.domain.grid.delta[0]
    dy = claw.solution.domain.grid.delta[1]
    assert test_name in expected_sols_dict.keys(), f"Test name {test_name} not found in {path_expected_sols}"
    qexpected = expected_sols_dict[test_name]
    diff_L1 = dx*dy*np.sum(np.abs(qtest-qexpected))
    return broadcast_from_rank0(diff_L1)

class TestAdvection2D:
    def test_classic_dimensional_split(self, use_petsc):
        err = error(test_name='classic_dim_split', solver_type='classic',
                         dimensional_split=True, use_petsc=use_petsc)
        assert err<1e-6

    def test_classic_unsplit_no_trans(self, use_petsc):
        err = error(test_name='classic_unsplit_no_trans', solver_type='classic',
                         dimensional_split=False,transverse_waves=0, use_petsc=use_petsc)
        assert err<1e-6

    def test_classic_unsplit_trans_inc(self, use_petsc):
        err = error(test_name='classic_unsplit_trans_inc',solver_type='classic',
                         dimensional_split=False,transverse_waves=1, use_petsc=use_petsc)
        assert err<1e-6
        
    def test_classic_unsplit_trans_cor(self, use_petsc):
        err = error(test_name='classic_unsplit_trans_cor', solver_type='classic',
                         dimensional_split=False,transverse_waves=2, use_petsc=use_petsc)
        assert err<1e-6
    
    def test_sharpclaw(self, use_petsc):
        err = error(test_name='sharpclaw', solver_type='sharpclaw', use_petsc=use_petsc)
        assert err<1e-6
