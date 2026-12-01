from clawpack.pyclaw.util import broadcast_from_rank0
import os
from itertools import chain
import numpy as np
from clawpack.pyclaw.util import check_diff
from . import acoustics_3d_interface

def check_error(**kwargs):

    claw = acoustics_3d_interface.setup(problem='homogeneous',mx=128,my=8,mz=8,disable_output=True,**kwargs)
    claw.run()

    q_final = claw.frames[-1].state.get_q_global()
    q_initial = claw.frames[0].state.get_q_global()
    if q_final is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)
    test_pressure = q_final[0,:,:,:]
    expected_pressure = q_initial[0,:,:,:]
    return broadcast_from_rank0(check_diff(expected_pressure, test_pressure, reltol=1e-1,
                                           delta=claw.solution.grid.delta))


class TestAcoustics3D:
    def test_classic(self, use_petsc):
        assert check_error(solver_type='classic', use_petsc=use_petsc) is None

    def test_sharpclaw(self, use_petsc):
        assert check_error(solver_type='sharpclaw', use_petsc=use_petsc) is None
