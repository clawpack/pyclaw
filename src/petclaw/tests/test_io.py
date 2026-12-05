import os

import pytest

# PetClaw's HDF5 I/O needs petsc4py, mpi4py, and h5py built with MPI support
# (it opens files with h5py's 'mpio' driver).  Skip if one of these is not
# installed, but let any other import error (e.g. an mpi4py that cannot load
# its MPI library) fail loudly.
for _module in ("petsc4py", "mpi4py.MPI", "h5py"):
    pytest.importorskip(_module, exc_type=ModuleNotFoundError)

import h5py
if not h5py.get_config().mpi:
    pytest.skip("PetClaw HDF5 I/O needs h5py built with MPI support",
                allow_module_level=True)

from clawpack import petclaw
from clawpack.pyclaw.tests import test_io


class TestPetClawIO(test_io.TestIO):
    # These tests are only safe on one MPI rank: tmp_path differs between
    # ranks, but PetClaw's HDF5 writer and reader open the file collectively,
    # so every rank must pass the same path.  To run them on more ranks, choose
    # the directory on rank 0 and broadcast it to the others.

    @property
    def solution(self):
        return petclaw.Solution()

    @property
    def file_formats(self):
        return ['hdf5']

    @property
    def this_dir(self):
        return os.path.dirname(os.path.abspath(__file__))

    @property
    def test_data_dir(self):
        return os.path.join(self.this_dir, '../../pyclaw/tests/test_data')

    # PetClaw cannot read binary output, so these inherited tests do not apply.
    # (PetClaw can write VTK through PETSc, but that is a different writer.)
    @pytest.mark.skip(reason="PetClaw cannot read binary output")
    def test_io_from_binary(self, tmp_path):
        pass

    @pytest.mark.skip(reason="reads binary regression data, which PetClaw "
                             "cannot read")
    def test_io_to_vtk(self, tmp_path):
        pass
