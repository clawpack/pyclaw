def test_acoustics_2d_variable_io(use_petsc, shared_tmp_path):
    """Test I/O on variable-coefficient 2D acoustics application

    Run the example, read its output files back and compare them with
    reference data.  With PetClaw this tests writing and reading the PETSc
    output format, including the aux file, on all MPI ranks.
    """
    import os
    from . import acoustics_2d_interface
    from clawpack.pyclaw import Solution
    from clawpack.pyclaw.util import check_diff
    from clawpack.pyclaw.util import get_q_global_all_ranks, get_aux_global_all_ranks
    thisdir = os.path.dirname(__file__)
    verify_dir = os.path.join(thisdir,'./io_test_verification')

    claw = acoustics_2d_interface.setup(outdir=shared_tmp_path,num_cells=(50,50),
                                        use_petsc=use_petsc)
    claw.run()

    # Expected solution (serial ASCII files, so each rank reads all of it)
    sol_0_expected = Solution()
    sol_0_expected.read(0,path=verify_dir,file_format='ascii',
                           file_prefix=None,read_aux=True)
    expected_aux = sol_0_expected.state.aux

    sol_20_expected = Solution()
    sol_20_expected.read(20,path=verify_dir,file_format='ascii',
                           file_prefix=None,read_aux=False)
    expected_q = sol_20_expected.state.q

    # Test solution
    sol_0_test = Solution()
    sol_0_test.read(0,path=claw.outdir,
                    file_format=claw.output_format,
                    file_prefix=None,read_aux=True,
                    options=claw.output_options)
    test_aux = get_aux_global_all_ranks(sol_0_test.state)

    sol_20_test = Solution()
    sol_20_test.read(20,path=claw.outdir,
                    file_format=claw.output_format,
                    file_prefix=None,read_aux=False,
                    options=claw.output_options)
    test_q = get_q_global_all_ranks(sol_20_test.state)

    q_err = check_diff(expected_q, test_q, reltol=1e-6)
    assert q_err is None, f"q read from the output files differs from the reference: {q_err}"
    aux_err = check_diff(expected_aux, test_aux, reltol=1e-6)
    assert aux_err is None, f"aux read from the output files differs from the reference: {aux_err}"
