from . import dam_break, sill
from clawpack.pyclaw.util import broadcast_from_rank0
import numpy as np
import pytest
import os

thisdir = os.path.dirname(__file__)
path_expected_sols = os.path.join(thisdir,'expected_sols.npy')
expected_sols_dict = np.load(path_expected_sols,allow_pickle=True).item()

def error(test_name,**kwargs):
    if "dambreak" in test_name:
        claw = dam_break.setup(**kwargs)
    elif "sill" in test_name:
        claw = sill.setup(**kwargs)
    else:
        raise ValueError(f"Test name {test_name} not recognized")
    claw.run()
    q = claw.frames[claw.num_output_times].state.get_q_global()
    if q is None:  # PetClaw on an MPI rank other than 0
        return broadcast_from_rank0(None)
    test_depth = q[0].reshape([-1])
    dx = claw.solution.domain.grid.delta[0]
    assert test_name in expected_sols_dict.keys(), f"Test name {test_name} not found in {path_expected_sols}"
    expected_depth = expected_sols_dict[test_name]
    diff_L1 = dx*np.sum(np.abs(test_depth-expected_depth))
    return broadcast_from_rank0(diff_L1)

class TestShallowWater1D:
    @pytest.mark.petsc_xfail(reason="PetClaw result for Python SharpClaw differs from serial; https://github.com/clawpack/pyclaw/issues/781")
    def test_dambreak(self, use_petsc):
        solver_types = ['classic','sharpclaw']
        riemann_solvers = ['hlle','roe']

        #Tests Fortran
        for solver_type in solver_types:
            for riemann_solver in riemann_solvers:
                test_name = f'dambreak_fortran_{solver_type}_{riemann_solver}'
                err = error(test_name=test_name, kernel_language="Fortran", solver_type=solver_type,
                            riemann_solver=riemann_solver, disable_output=True, use_petsc=use_petsc)
                assert err<1e-6, f"Test {test_name} failed"
        #Tests Python
        for solver_type in solver_types:
            test_name = f'dambreak_python_{solver_type}'
            err = error(test_name=test_name, kernel_language="Python", solver_type=solver_type,
                        riemann_solver="hlle", disable_output=True, use_petsc=use_petsc)
            assert err<1e-6, f"Test {test_name} failed"
        
    def test_sill(self, use_petsc):
        for kernel_language in ['Fortran','Python']:
            test_name = f'sill_{kernel_language}'
            err = error(test_name=test_name, kernel_language=kernel_language, outdir=None, use_petsc=use_petsc)
            assert err<1e-6, f"Test {test_name} failed"
    
    