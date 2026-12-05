from . import dam_break, sill
from clawpack.pyclaw.util import get_q_global_all_ranks
import numpy as np
import pytest
import os

thisdir = os.path.dirname(__file__)
path_expected_sols = os.path.join(thisdir,'expected_sols.npy')
expected_sols_dict = np.load(path_expected_sols,allow_pickle=True).item()

def error(test_name,**kwargs):
    assert test_name in expected_sols_dict.keys(), f"Test name {test_name} not found in {path_expected_sols}"
    if "dambreak" in test_name:
        claw = dam_break.setup(**kwargs)
    elif "sill" in test_name:
        claw = sill.setup(**kwargs)
    else:
        raise ValueError(f"Test name {test_name} not recognized")
    claw.run()
    q = get_q_global_all_ranks(claw.frames[claw.num_output_times].state)
    test_depth = q[0].reshape([-1])
    dx = claw.solution.domain.patch.delta[0]
    expected_depth = expected_sols_dict[test_name]
    diff_L1 = dx*np.sum(np.abs(test_depth-expected_depth))
    return diff_L1

class TestShallowWater1D:
    @pytest.mark.parametrize("solver_type, riemann_solver", [
        ('classic', 'hlle'),
        ('classic', 'roe'),
        ('sharpclaw', 'hlle'),
        ('sharpclaw', 'roe'),
    ])
    def test_dambreak_fortran(self, solver_type, riemann_solver, use_petsc):
        test_name = f'dambreak_fortran_{solver_type}_{riemann_solver}'
        err = error(test_name=test_name, kernel_language="Fortran", solver_type=solver_type,
                    riemann_solver=riemann_solver, disable_output=True, use_petsc=use_petsc)
        assert err<1e-6, f"Test {test_name} failed"

    # The Python SharpClaw result differs from serial whenever the domain is
    # split between ranks (2 or 4 ranks), so it passes only on 1 rank.
    _python_sharpclaw_xfail = pytest.mark.petsc_xfail(
        reason="PetClaw result for Python SharpClaw on several ranks differs from serial; https://github.com/clawpack/pyclaw/issues/781",
        ranks=(2, 4))

    @pytest.mark.parametrize("solver_type", [
        'classic',
        pytest.param('sharpclaw', marks=_python_sharpclaw_xfail),
    ])
    def test_dambreak_python(self, solver_type, use_petsc):
        test_name = f'dambreak_python_{solver_type}'
        err = error(test_name=test_name, kernel_language="Python", solver_type=solver_type,
                    riemann_solver="hlle", disable_output=True, use_petsc=use_petsc)
        assert err<1e-6, f"Test {test_name} failed"
        
    def test_sill(self, use_petsc):
        for kernel_language in ['Fortran','Python']:
            test_name = f'sill_{kernel_language}'
            err = error(test_name=test_name, kernel_language=kernel_language, outdir=None, use_petsc=use_petsc)
            assert err<1e-6, f"Test {test_name} failed"
    
    