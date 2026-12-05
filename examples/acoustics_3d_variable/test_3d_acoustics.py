from clawpack.pyclaw.util import get_q_global_all_ranks
import os
from itertools import chain
import numpy as np
from clawpack.pyclaw.util import check_diff
from . import acoustics_3d_interface

def check_error(**kwargs):

    claw = acoustics_3d_interface.setup(problem='homogeneous',mx=128,my=8,mz=8,disable_output=True,**kwargs)
    claw.run()

    q_final = get_q_global_all_ranks(claw.frames[-1].state)
    q_initial = get_q_global_all_ranks(claw.frames[0].state)
    test_pressure = q_final[0,:,:,:]
    expected_pressure = q_initial[0,:,:,:]
    return check_diff(expected_pressure, test_pressure, reltol=1e-1,
                      delta=claw.solution.patch.delta)


class TestAcoustics3D:
    def test_classic(self, use_petsc):
        assert check_error(solver_type='classic', use_petsc=use_petsc) is None

    def test_sharpclaw(self, use_petsc):
        assert check_error(solver_type='sharpclaw', use_petsc=use_petsc) is None
