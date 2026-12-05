from . import psystem_2d
import glob
import numpy as np
import os

thisdir = os.path.dirname(__file__)


class TestPsystem2D:
    def test_psystem2d_gauges(self, use_petsc, shared_tmp_path):
        claw = psystem_2d.setup(kernel_language='Fortran',solver_type='classic', 
                                 outdir=shared_tmp_path, cells_per_layer=6, tfinal=1.,
                                 use_petsc=use_petsc)
        claw.run()
        test_state = claw.solution.state
        gauge_files = test_state.grid.gauge_files
        test_gauge_data_mem = test_state.gauge_data
        # Under PetClaw each rank has only the gauges in its part of the
        # domain.  Each rank checks its own gauges and collects what is wrong
        # with them; then the ranks combine their results, so that all of
        # them make the same assertions and stay in step.
        num_gauges = len(gauge_files)
        failures = []
        for i, gauge in enumerate(gauge_files):
            try:
                test_gauge_data_io = np.loadtxt(gauge.name)
                verify_file = os.path.join(thisdir,'verify_' + gauge.name.split('/')[-1])
                expected_gauge = np.loadtxt(verify_file)
                if not np.allclose(expected_gauge, test_gauge_data_mem[i]):
                    failures.append(f'Error with data in memory, gauge file: {gauge.name}.')
                if not np.allclose(expected_gauge, test_gauge_data_io):
                    failures.append(f'Error with data in file, gauge file: {gauge.name}.')
            except Exception as e:
                failures.append(f'{type(e).__name__} for gauge file {gauge.name}: {e}')
        if use_petsc:
            from mpi4py import MPI
            num_gauges = MPI.COMM_WORLD.allreduce(num_gauges)
            failures = sum(MPI.COMM_WORLD.allgather(failures), [])
        num_expected = len(glob.glob(os.path.join(thisdir, 'verify_gauge*.txt')))
        assert num_gauges == num_expected, \
            f'{num_gauges} gauges in all, expected {num_expected}.'
        assert not failures, '\n'.join(failures)
