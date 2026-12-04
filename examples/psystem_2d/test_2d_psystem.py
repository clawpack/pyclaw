from . import psystem_2d
import glob
import numpy as np
import os

thisdir = os.path.dirname(__file__)


class TestPsystem2D:
    def test_psystem2d_gauges(self, use_petsc):
        tempdir = os.path.join(thisdir,'_for_temp_pyclaw_test')
        claw = psystem_2d.setup(kernel_language='Fortran',solver_type='classic', 
                                 outdir=tempdir, cells_per_layer=6, tfinal=1.,
                                 use_petsc=use_petsc)
        claw.run()
        test_state = claw.solution.state
        gauge_files = test_state.grid.gauge_files
        test_gauge_data_mem = test_state.gauge_data
        # Under PetClaw each rank has only the gauges in its part of the
        # domain.  Check that together the ranks have all of them, before any
        # rank-local assertion can put the ranks out of step.
        num_gauges = len(gauge_files)
        if use_petsc:
            from petsc4py import PETSc
            num_gauges = PETSc.COMM_WORLD.tompi4py().allreduce(num_gauges)
        num_expected = len(glob.glob(os.path.join(thisdir, 'verify_gauge*.txt')))
        assert num_gauges == num_expected, \
            f'{num_gauges} gauges in all, expected {num_expected}.'
        expected_gauges=[]
        for i, gauge in enumerate(gauge_files):
            test_gauge_data_io = np.loadtxt(gauge.name)
            verify_file = os.path.join(thisdir,'verify_' + gauge.name.split('/')[-1])
            expected_gauges.append(np.loadtxt(verify_file))
            diff_mem = np.allclose(expected_gauges[i], test_gauge_data_mem[i])
            diff_io = np.allclose(expected_gauges[i], test_gauge_data_io)
            assert diff_mem, f'Error with data in memory, gauge index: {i}.'
            assert diff_io, f'Error with data in file, gauge index: {i}.'
