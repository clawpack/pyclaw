from . import radial_dam_break, sill
from clawpack.pyclaw.util import broadcast_from_rank0
import numpy as np
import pytest
import os

thisdir = os.path.dirname(__file__)
path_expected_sols = os.path.join(thisdir,'expected_sols.npy')
expected_sols_dict = np.load(path_expected_sols,allow_pickle=True).item()

def error(test_name,**kwargs):
    assert test_name in expected_sols_dict.keys(), f"Test name {test_name} not found in {path_expected_sols}"
    if "dambreak" in test_name:
        claw = radial_dam_break.setup(**kwargs)
    elif "sill" in test_name:
        claw = sill.setup(**kwargs)
    else:
        raise ValueError(f"Test name {test_name} not recognized")
    claw.run()
    q = claw.frames[claw.num_output_times].state.get_q_global()
    if q is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)
    test_depth = q[0].reshape([-1])
    dx,dy = claw.solution.domain.grid.delta
    expected_depth = expected_sols_dict[test_name]
    diff_L1 = dx*dy*np.sum(np.abs(test_depth-expected_depth))
    return broadcast_from_rank0(diff_L1)

class TestShallowWater2D:
    _classic_xfail = pytest.mark.petsc_xfail(
        reason="PetClaw result on 4 ranks differs from serial; https://github.com/clawpack/pyclaw/issues/781")

    @pytest.mark.parametrize("solver_type, riemann_solver", [
        pytest.param('classic', 'hlle', marks=_classic_xfail),
        pytest.param('classic', 'roe', marks=_classic_xfail),
        ('sharpclaw', 'hlle'),
        ('sharpclaw', 'roe'),
    ])
    def test_radialdambreak(self, solver_type, riemann_solver, use_petsc):
        test_name = f'radialdambreak_{solver_type}_{riemann_solver}'
        err = error(test_name=test_name, solver_type=solver_type,
                    riemann_solver=riemann_solver, disable_output=True, use_petsc=use_petsc)
        assert err<1e-5, f"Test {test_name} failed"
        
    @pytest.mark.petsc_xfail(reason="PetClaw result differs from serial, even on 1 rank; https://github.com/clawpack/pyclaw/issues/781")
    def test_sill(self, use_petsc):
        err = error(test_name="sill", outdir=None, use_petsc=use_petsc)
        assert err<1e-6, "Test sill failed"
    
    