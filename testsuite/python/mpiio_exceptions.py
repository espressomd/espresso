#
# Copyright (C) 2022-2026 The ESPResSo project
#
# This file is part of ESPResSo.
#
# ESPResSo is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# ESPResSo is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

import espressomd
import espressomd.interactions
import espressomd.io
import espressomd.code_info

import unittest as ut
import os
import struct
import tempfile


class MPIIOMockGenerator:
    """Mock MPI-IO files."""

    def __init__(self, root):
        self.root = root
        self.counter = 0

    def _create_file(self, fn, mode, content=b''):
        with open(os.open(fn, os.O_CREAT | os.O_WRONLY, mode), 'wb') as f:
            f.write(content)

    def create(self, *suffixes, read_only=True, from_ref=None):
        mode = 0o444 if read_only else 0o777
        filepath = os.path.join(self.root, f'testdata.mpiio.{self.counter}')
        filepath_derived = []
        for suffix in suffixes:
            derived = f'{filepath}.{suffix}'
            content = b''
            if from_ref is not None:
                with open(f'{from_ref}.{suffix}', 'rb') as f:
                    content = f.read()
            self._create_file(derived, mode, content)
            filepath_derived.append(derived)
        if len(filepath_derived) == 1:
            filepath_derived = filepath_derived[0]
        self.counter += 1
        return filepath, filepath_derived


@ut.skipIf(espressomd.code_info.toolchain()["CMAKE_CXX_COMPILER_ID"] == "NVHPC",
           "NVHPC toolchain is not supported")
class MPIIOTest(ut.TestCase):
    """
    Test class for the MPI-IO core functionality.
    Check for exceptions when data cannot be read or written.
    With 1 MPI rank, fatal errors are just exceptions.
    """

    system = espressomd.system.System(box_l=[1, 1, 1])
    n_nodes = system.cell_system.get_state()["n_nodes"]

    @classmethod
    def setUpClass(cls):
        cls.temp_dir = tempfile.TemporaryDirectory()

    @classmethod
    def tearDownClass(cls):
        cls.temp_dir.cleanup()

    @ut.skipIf(n_nodes != 1, "only works on 1 MPI rank")
    def test_exceptions(self):
        generator = MPIIOMockGenerator(self.temp_dir.name)
        mpiio = espressomd.io.mpiio.Mpiio(system=self.system)

        # generate reference data
        self.system.part.add(pos=[0, 0, 0])
        path_ref = generator.create()[0]
        mpiio.write(path_ref, types=True)
        self.system.part.clear()

        # check reference data is valid
        mpiio.read(path_ref, types=True)
        self.system.part.clear()

        with self.assertRaisesRegex(RuntimeError, "Parameter 'system' is missing"):
            espressomd.io.mpiio.Mpiio()

        # since root (user id 0) doesn't respect read/write permissions,
        # exceptions caused by read-only files cannot be checked
        if os.geteuid() != 0:
            # exception when the metadata cannot be written
            path, fn = generator.create('head', read_only=True)
            with self.assertRaisesRegex(RuntimeError, f'Could not open file "{fn}"'):
                mpiio.write(path, types=True)

            # exception when the payload cannot be written
            path, fn = generator.create('pref', read_only=True)
            with self.assertRaisesRegex(RuntimeError, f'Could not open file "{fn}"'):
                mpiio.write(path, types=True)

            # exception when calculating the size of a non-existent file
            path, _ = generator.create(read_only=True)
            fn = f'{path}.pref'
            with self.assertRaisesRegex(RuntimeError, f'Could not get file size of "{fn}"'):
                mpiio.read(path, types=True)

        # exception when the MPI world size differs for reading and writing
        # (empty .pref file -> data was written with MPI world size of 0)
        path, _ = generator.create('id', 'pref', read_only=True)
        with self.assertRaisesRegex(RuntimeError, f'Trying to read a file with a different COMM size than at point of writing'):
            mpiio.read(path, types=True)

        # exception when the particle types don't exist
        path, _ = generator.create(
            'pref', 'id', 'head', read_only=False, from_ref=path_ref)
        fn = f'{path}.type'
        with self.assertRaisesRegex(RuntimeError, f'Could not open file "{fn}"'):
            mpiio.read(path, types=True)

        # exception when the metadata doesn't exist
        path, _ = generator.create(
            'id', 'pref', read_only=False, from_ref=path_ref)
        fn = f'{path}.head'
        with self.assertRaisesRegex(RuntimeError, f'Could not open file "{fn}"'):
            mpiio.read(path, types=True)

        # exception when the metadata is empty
        with open(fn, 'wb'):
            pass
        with self.assertRaisesRegex(RuntimeError, f'Could not read file "{fn}"'):
            mpiio.read(path, types=True)

        # exception when reading data that was not written to disk
        # (empty .pref file -> data was written with MPI world size of 0)
        path, _ = generator.create(
            'id', 'pref', 'head', read_only=False, from_ref=path_ref)
        with self.assertRaisesRegex(RuntimeError, f'Requesting to read fields which were not dumped'):
            mpiio.read(path, types=True, bonds=True)

    @ut.skipIf(n_nodes != 1, "only works on 1 MPI rank")
    def test_malformed_bond_file(self):
        mpiio = espressomd.io.mpiio.Mpiio(system=self.system)
        harmonic = espressomd.interactions.HarmonicBond(k=1., r_0=0.)
        self.system.bonded_inter.add(harmonic)
        self.system.part.add(id=[0, 1], pos=[[0, 0, 0], [0.5, 0, 0]])
        self.system.bonds[harmonic].add((0, 1))
        path = os.path.join(self.temp_dir.name, 'malformed_bonds.mpiio')
        mpiio.write(path, types=True, bonds=True)
        self.system.part.clear()

        # replace the number of particles of the bond (0, 1) by a number
        # larger than the maximal number of particles in a bond
        fn = f'{path}.bond'
        with open(fn, 'rb') as f:
            content = f.read()
        bond = struct.pack('=4i', harmonic._bond_id, 2, 0, 1)
        self.assertEqual(content.count(bond), 2)
        content = content.replace(
            bond, struct.pack('=4i', harmonic._bond_id, 7, 0, 1))
        with open(fn, 'wb') as f:
            f.write(content)
        with self.assertRaisesRegex(RuntimeError, f'Malformed bond file .* "{fn}"'):
            mpiio.read(path, types=True, bonds=True)
        self.system.part.clear()
        self.system.bonded_inter.clear()

    @ut.skipIf(n_nodes != 1, "only works on 1 MPI rank")
    def test_bond_file_with_unknown_bonded_ias(self):
        mpiio = espressomd.io.mpiio.Mpiio(system=self.system)
        harmonic = espressomd.interactions.HarmonicBond(k=1., r_0=0.)
        self.system.bonded_inter.add(harmonic)
        bond_id = harmonic._bond_id
        self.system.part.add(id=[0, 1], pos=[[0, 0, 0], [0.5, 0, 0]])
        self.system.bonds[harmonic].add((0, 1))
        path = os.path.join(self.temp_dir.name, 'unknown_bonds.mpiio')
        mpiio.write(path, types=True, bonds=True)
        self.system.part.clear()
        self.system.bonded_inter.clear()
        fn = f'{path}.bond'
        msg = f'Bond file uses bonded interactions that are not defined .* "{fn}"'

        # the bonded interaction doesn't exist
        with self.assertRaisesRegex(RuntimeError, msg):
            mpiio.read(path, types=True, bonds=True)
        self.system.part.clear()

        # the bonded interaction has a different number of partners
        angle = espressomd.interactions.AngleHarmonic(bend=1., phi0=1.)
        self.system.bonded_inter[bond_id] = angle
        with self.assertRaisesRegex(RuntimeError, msg):
            mpiio.read(path, types=True, bonds=True)
        # neither particles nor bonds were stored: the bonded interaction
        # can be deleted before the particles are cleared
        self.assertEqual(len(self.system.part), 0)
        self.system.bonded_inter.clear()
        self.system.part.clear()


if __name__ == '__main__':
    ut.main()
