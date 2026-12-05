"Runs the test problem."

def test_cubic(use_petsc):
    import numpy as np
    from . import cubic
    from clawpack.pyclaw.util import get_q_global_all_ranks

    claw = cubic.setup(solver_type="sharpclaw", use_petsc=use_petsc)
    # For the classic solver with solver.limiters = pyclaw.limiters.tvd.vanleer,
    # nonclassical solutions occur...
    claw.run()
    sol = get_q_global_all_ranks(claw.solution.state)

    # Global cell centers (state.grid is only the local part under PetClaw)
    patch = claw.solution.domain.patch
    xc = patch.lower_global[0] + (np.arange(patch.num_cells_global[0]) + 0.5)*patch.delta[0]
    qL = 4.0
    qR = -2.0
    x0 = -0.5 + (qL**3 - qR**3) / (qL - qR) * 0.2
    expected_sol = (xc < x0) * qL + (xc >= x0) * qR
    test_err = np.linalg.norm(expected_sol - sol, ord=1) / len(xc)
    print(test_err)
    assert test_err < 1.e-3


if __name__=="__main__":
    import nose
    nose.main()
