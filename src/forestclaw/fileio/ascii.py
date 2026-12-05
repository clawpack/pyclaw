#!/usr/bin/env python
# encoding: utf-8
r"""
Routines for reading and writing an ascii output file from ForestClaw
"""
import logging
import numpy as np
# import clawpack.forestclaw as forestclaw
from clawpack import forestclaw

from clawpack.pyclaw.fileio import ascii as pyclaw_ascii
from clawpack.pyclaw.util import read_data_line



logger = logging.getLogger('pyclaw.fileio')


def write(solution, frame, path, file_prefix='fort', write_aux=False,
          options={}, write_p=False):
    r"""Write a solution in ForestClaw ASCII format.

    Same as :func:`clawpack.pyclaw.fileio.ascii.write`, except that each patch
    header also contains the block number and MPI rank, and the fort.t file
    records the format as ``forestclaw``.
    """
    pyclaw_ascii.write(solution, frame, path, file_prefix=file_prefix,
                       write_aux=write_aux, options=options, write_p=write_p,
                       patch_header_writer=write_patch_header,
                       file_format_label='forestclaw')


def read(solution, frame, path='./', file_prefix='fort', read_aux=False,
         options={}):
    r"""Read a solution in ForestClaw ASCII format.

    Same as :func:`clawpack.pyclaw.fileio.ascii.read`, except that each patch
    header is read with :func:`read_patch_header`, which also reads the block
    number and MPI rank.
    """
    pyclaw_ascii.read(solution, frame, path=path, file_prefix=file_prefix,
                      read_aux=read_aux, options=options,
                      patch_header_reader=read_patch_header)


def write_patch_header(f, patch):
    f.write("%5i                  patch_number\n" % patch.patch_index)
    f.write("%5i                  AMR_level\n" % patch.level)
    f.write("%5i                  block_number\n" % patch.block_number)
    f.write("%5i                  mpi_rank\n" % patch.mpi_rank)
    for dim in patch.dimensions:
        f.write("%5i                  m%s\n" % (dim.num_cells, dim.name))
    for dim in patch.dimensions:
        f.write("%18.8e     %slow\n" % (dim.lower, dim.name))
    for dim in patch.dimensions:
        f.write("%18.8e     d%s\n" % (dim.delta, dim.name))

    f.write("\n")


def read_patch_header(f, num_dim):
    r"""Read header describing the next patch

    :Input:
     - *f* - (file) Handle to open file
     - *num_dim* - (int) Number of dimensions

    :Output:
     - *patch* - (clawpack.pyclaw.geometry.Patch) Initialized patch represented
       by the header data.
    """

    n = np.zeros((num_dim))
    d = np.zeros((num_dim))
    lower = np.zeros((num_dim))

    patch_index = read_data_line(f, data_type=int)
    level = read_data_line(f, data_type=int)
    block_number = read_data_line(f, data_type=int)
    mpi_rank = read_data_line(f, data_type=int)
    for i in range(num_dim):
        n[i] = read_data_line(f, data_type=int)
    for i in range(num_dim):
        lower[i] = read_data_line(f)
    for i in range(num_dim):
        d[i] = read_data_line(f)

    blank = f.readline()

    # Construct the patch
    # Since we do not have names here, we will construct the patch with
    # dimension names x,y,z
    names = ['x', 'y', 'z']
    dimensions = [forestclaw.geometry.Dimension(lower[i], lower[i] + n[i] * d[i],
                  n[i], name=names[i]) for i in range(num_dim)]
    patch = forestclaw.geometry.Patch(dimensions)

    # Add AMR attributes:
    patch.patch_index = patch_index
    patch.level = level

    # Add ForestClaw attributes
    patch.block_number = block_number
    patch.mpi_rank = mpi_rank

    return patch
