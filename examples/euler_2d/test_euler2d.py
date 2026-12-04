from . import quadrants, shock_bubble_interaction, shock_forward_step
from clawpack.pyclaw.util import broadcast_from_rank0
import numpy as np
import pytest
from pytest import importorskip
import os

thisdir = os.path.dirname(__file__)
path_expected_sols = os.path.join(thisdir,'expected_sols.npy')
expected_sols_dict = np.load(path_expected_sols,allow_pickle=True).item()

def error(test_name,**kwargs):
    assert test_name in expected_sols_dict.keys(), f"Test name {test_name} not found in {path_expected_sols}"
    if "quadrants" in test_name:
        claw = quadrants.setup(**kwargs)
    elif "shock_bubble_interaction" in test_name:
        claw = shock_bubble_interaction.setup(**kwargs)
    elif "shock_forward_step" in test_name:
        claw = shock_forward_step.setup(**kwargs)
    else:
        raise ValueError(f"Test name {test_name} not recognized")
    claw.run()
    q = claw.frames[claw.num_output_times].state.get_q_global()
    if q is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)
    density_test = q[0].reshape([-1])
    dx = claw.solution.domain.grid.delta[0]
    dy = claw.solution.domain.grid.delta[1]
    density_expected = expected_sols_dict[test_name]
    diff_L1 = dx*dy*np.sum(np.abs(density_test-density_expected))
    return broadcast_from_rank0(diff_L1)

class TestEuler2D:
    @pytest.mark.petsc_xfail(reason="PetClaw result on 4 ranks differs from serial; https://github.com/clawpack/pyclaw/issues/781")
    def test_quadrants_hlle(self, use_petsc):
        err = error(test_name='quadrants_hlle', riemann_solver='hlle', use_petsc=use_petsc)
        assert err<1e-6

    @pytest.mark.petsc_xfail(reason="PetClaw result on 4 ranks differs from serial; https://github.com/clawpack/pyclaw/issues/781")
    def test_quadrants_roe(self, use_petsc):
        err = error(test_name='quadrants_roe', riemann_solver='roe', use_petsc=use_petsc)
        assert err<1e-6

    def test_shock_bubble_interaction(self, use_petsc):
        _ = importorskip("scipy") # skip test if scipy is not installed
        err = error(test_name='shock_bubble_interaction', mx=160, my=40, tfinal=0.2, num_output_times=1,
                    disable_output=True, use_petsc=use_petsc)
        assert err<1e-6
    
    # def test_shock_forward_step(self):
    #     assert error(test_name='shock_forward_step',tfinal=0.1)<1e-6