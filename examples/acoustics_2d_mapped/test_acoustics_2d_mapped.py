from . import acoustics_2d_inclusions
from clawpack.pyclaw.util import broadcast_from_rank0
import numpy as np
from clawpack.pyclaw.util import check_diff
import os

def check_error(data_filename,**kwargs):

    claw = acoustics_2d_inclusions.setup(disable_output=True,**kwargs)
    claw.run()
    q = claw.frames[-1].state.get_q_global()
    if q is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)
    test_pressure = q[0,:,:]

    thisdir = os.path.dirname(__file__)
    expected_pressure = np.load(os.path.join(thisdir, 'pressure.npz'))['arr_0']
    test_err = np.max(np.abs(expected_pressure[:].reshape(-1) - 
                             test_pressure[:].reshape(-1)))
    return broadcast_from_rank0(check_diff(0, test_err, abstol=1e-7))


def test_classic(use_petsc):
    assert check_error('verify_classic.txt',solver_type='classic',
                       num_cells=100,num_output_times=1,use_petsc=use_petsc) is None
