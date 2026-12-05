from . import acoustics_2d
from clawpack.pyclaw.util import get_q_global_all_ranks
import numpy as np
from clawpack.pyclaw.util import check_diff
import os

def check_error(data_filename,**kwargs):

    claw = acoustics_2d.setup(disable_output=True,**kwargs)
    claw.run()

    q = get_q_global_all_ranks(claw.frames[-1].state)
    test_pressure = q[0,:,:]
    thisdir = os.path.dirname(__file__)
    expected_pressure = np.loadtxt(os.path.join(thisdir,data_filename))
    return check_diff(expected_pressure, test_pressure, reltol=1e-3,
                      delta=claw.solution.patch.delta)


class TestAcoustics2D:
    def test_classic(self, use_petsc):
        assert check_error('verify_classic.txt',solver_type='classic', use_petsc=use_petsc) is None

    def test_classic_ptwise(self, use_petsc):
        assert check_error('verify_classic.txt',solver_type='classic',ptwise=True, use_petsc=use_petsc) is None

    def test_sharpclaw(self, use_petsc):
        assert check_error('verify_sharpclaw.txt',solver_type='sharpclaw', use_petsc=use_petsc) is None

    def test_sharpclaw_multistep(self, use_petsc):
        assert check_error('verify_sharpclaw_lmm.txt',solver_type='sharpclaw',
                           time_integrator='SSPLMMk2', use_petsc=use_petsc) is None
