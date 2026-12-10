#
# Copyright (C) 2010-2026 The ESPResSo project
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

import unittest as ut
import unittest_decorators as utx
import espressomd
import espressomd.propagation
import numpy as np


class ParticleSliceTest(ut.TestCase):

    system = espressomd.System(box_l=3 * [10])

    def setUp(self):
        self.fix_flags = [[False, False, False], [False, False, True]]
        self.p0 = self.system.part.add(pos=[0, 0, 0])
        self.p1 = self.system.part.add(pos=[0, 0, 1])
        self.p2 = self.system.part.add(pos=[0, 0, 2])
        self.p3 = self.system.part.add(pos=[0, 0, 3])

        self.all_partcls = self.system.part.all()
        self.p0p1 = self.system.part.by_ids([0, 1])
        self.p2p3 = self.system.part.by_ids([2, 3])

        if espressomd.has_features(["EXTERNAL_FORCES"]):
            self.p1.fix = self.fix_flags[1]
            np.testing.assert_array_equal(
                np.copy(self.p0.fix), self.fix_flags[0])
            np.testing.assert_array_equal(
                np.copy(self.p1.fix), self.fix_flags[1])
            np.testing.assert_array_equal(
                np.copy(self.p0p1.fix), self.fix_flags)

    def tearDown(self):
        self.system.part.clear()

    @utx.skipIfMissingFeatures(["EXTERNAL_FORCES"])
    def test_1_set_different_values(self):
        self.fix_flags[0] = [True, False, False]
        self.fix_flags[1] = [True, False, False]
        self.p0p1.fix = self.fix_flags
        np.testing.assert_array_equal(
            np.copy(self.p0p1.fix), self.fix_flags)

    @utx.skipIfMissingFeatures(["EXTERNAL_FORCES"])
    def test_2_set_same_value(self):
        self.fix_flags[0] = [False, True, False]
        self.fix_flags[1] = [False, True, False]
        self.p0p1.fix = self.fix_flags[1]
        np.testing.assert_array_equal(
            np.copy(self.p0p1.fix), self.fix_flags)

    @utx.skipIfMissingFeatures(["EXTERNAL_FORCES"])
    def test_3_set_one_value(self):
        self.fix_flags[1] = [False, False, True]
        self.p1.fix = self.fix_flags[1]
        np.testing.assert_array_equal(
            np.copy(self.p0p1.fix), self.fix_flags)

    @utx.skipIfMissingFeatures(["EXTERNAL_FORCES"])
    def test_4_str(self):
        self.assertEqual(repr(self.p0.fix),
                         repr(np.array([False, False, False])))
        self.assertEqual(repr(self.p0p1.fix),
                         repr(np.array([[False, False, False],
                                        [False, False, True]])))

    def test_pos_str(self):
        self.p0.pos = [0, 0, 0]
        self.p1.pos = [0, 0, 1]
        self.assertEqual(repr(self.p0.pos),
                         repr(np.array([0.0, 0.0, 0.0])))
        self.assertEqual(repr(self.p0p1.pos),
                         repr(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])))

    def test_pos(self):
        box_l = self.system.box_l
        self.p0.pos = [-1, 2, box_l[2] + 3]
        self.p1.pos = [0, 0, 1]
        np.testing.assert_equal(
            np.copy(self.p0p1.image_box), [[-1, 0, 1], [0, 0, 0]])
        np.testing.assert_allclose(
            np.copy(self.p0p1.pos), [[-1, 2, box_l[2] + 3], [0, 0, 1]])
        np.testing.assert_allclose(
            np.copy(self.p0p1.pos_folded), [[box_l[0] - 1, 2, 3], [0, 0, 1]])

    @utx.skipIfMissingFeatures(["ELECTROSTATICS"])
    def test_charges(self):
        self.p0.q = 1.3
        self.assertEqual(self.p0.q, 1.3)
        self.p0p1.q = 2.0
        self.assertEqual(self.p0.q, 2)
        self.assertEqual(self.p1.q, 2)
        self.p0p1.q = 3
        self.assertEqual(self.p0.q, 3)
        self.assertEqual(self.p1.q, 3)
        self.p0p1.q = [-1, 1.0]
        self.assertEqual(self.p0.q, -1)
        self.assertEqual(self.p1.q, 1)
        qs = self.p0p1.q
        self.assertEqual(qs[0], -1)
        self.assertEqual(qs[1], 1)

    @utx.skipIfMissingFeatures(["MASS"])
    def test_masses(self):
        ps = self.system.part.by_ids([0, 1, 2])
        # handle Utils::Vector3d
        ps.mass = [1.5, 2.5, 2.5]
        np.testing.assert_allclose(np.copy(ps.mass), [1.5, 2.5, 2.5])
        # handle Utils::Vector3i
        ps.mass = [3, 1, 3]
        np.testing.assert_allclose(np.copy(ps.mass), [3., 1., 3.])
        # handle std::vector<Variant>
        ps.mass = [4.5, 5, 2]
        np.testing.assert_allclose(np.copy(ps.mass), [4.5, 5., 2.])

    def test_propagation(self):
        Propagation = espressomd.propagation.Propagation
        self.p0.propagation = Propagation.TRANS_LANGEVIN
        self.p1.propagation = Propagation.NONE
        props = self.p0p1.propagation
        self.assertIsInstance(props[0], Propagation)
        self.assertIsInstance(props[1], Propagation)
        self.assertEqual(props[0], Propagation.TRANS_LANGEVIN)
        self.assertEqual(props[1], Propagation.NONE)
        self.p0p1.propagation = [Propagation.NONE, Propagation.TRANS_NEWTON]
        props = self.p0p1.propagation
        self.assertIsInstance(props[0], Propagation)
        self.assertIsInstance(props[1], Propagation)
        self.assertEqual(props[0], Propagation.NONE)
        self.assertEqual(props[1], Propagation.TRANS_NEWTON)

    def test_types(self):
        # Set types on slices

        # scalar
        self.all_partcls.type = 0
        self.assertEqual(repr(self.all_partcls.type),
                         repr(np.array([0, 0, 0, 0])))

        # list
        self.p0p1.type = [1, 2]
        self.assertEqual(self.p0.type, 1)
        self.assertEqual(self.p1.type, 2)
        self.assertEqual(self.p2.type, 0)
        self.assertEqual(self.p3.type, 0)
        self.assertEqual(repr(self.all_partcls.type),
                         repr(np.array([1, 2, 0, 0])))

        self.all_partcls.type = 0

        # tuple
        self.p0p1.type = (1, 2)
        self.assertEqual(self.p0.type, 1)
        self.assertEqual(self.p1.type, 2)
        self.assertEqual(self.p2.type, 0)
        self.assertEqual(self.p3.type, 0)
        self.assertEqual(repr(self.all_partcls.type),
                         repr(np.array([1, 2, 0, 0])))

        # invalid values
        with self.assertRaisesRegex(ValueError, "attribute 'type' of 'ParticleHandle' must be an integer >= 0"):
            self.all_partcls.type = -1
        with self.assertRaisesRegex(RuntimeError, "Provided argument of type.* is not convertible to.* because it contains a value that is not convertible to 'int'"):
            self.p2p3.type = 1.

        # incorrect number of types
        with self.assertRaisesRegex(Exception, r"Value shape \(2,\) does not broadcast to attribute shape \(\)"):
            self.all_partcls.type = [1, 2]
        with self.assertRaisesRegex(Exception, r"Value shape \(5,\) does not broadcast to attribute shape \(\)"):
            self.all_partcls.type = [0, 1, 2, 3, 4]

        # missing parameters
        with self.assertRaisesRegex(RuntimeError, "Parameter 'all_bonds_ids' is missing"):
            self.all_partcls.call_method("set_param_parallel", name="bonds",
                                         all_bonds_partner_ids=[])
        with self.assertRaisesRegex(RuntimeError, "Parameter 'all_bonds_partner_ids' is missing"):
            self.all_partcls.call_method("set_param_parallel", name="bonds",
                                         all_bonds_ids=[])
        with self.assertRaisesRegex(RuntimeError, "Parameter 'values' is missing"):
            self.all_partcls.call_method("set_param_parallel", name="type")

    def test_bonds_within_slice(self):
        """Bonds between particles of the same slice survive the assignment."""
        fene = espressomd.interactions.FeneBond(k=1, d_r_max=1, r_0=1)
        angle = espressomd.interactions.AngleHarmonic(bend=1., phi0=np.pi)
        self.system.bonded_inter.add(fene)
        self.system.bonded_inter.add(angle)

        # the partner is processed after the owner
        self.p0p1.bonds = [[(fene, 1)], []]
        self.assertEqual(self.all_partcls.bonds,
                         [((fene, 1),), (), (), ()])
        # the partner is processed before the owner
        self.p0p1.bonds = [[], [(fene, 0)]]
        self.assertEqual(self.all_partcls.bonds,
                         [(), ((fene, 0),), (), ()])
        # bonds in both directions
        self.p0p1.bonds = [[(fene, 1)], [(fene, 0)]]
        self.assertEqual(self.all_partcls.bonds,
                         [((fene, 1),), ((fene, 0),), (), ()])
        # angle bond over the whole slice, the owner in the middle
        self.all_partcls.bonds = [[], [(angle, 0, 2)], [(fene, 3)], []]
        self.assertEqual(self.all_partcls.bonds,
                         [(), ((angle, 0, 2),), ((fene, 3),), ()])

        # bonds owned by particles outside the slice are kept, even when
        # all their partners are in the slice
        self.all_partcls.bonds = []
        self.p2.bonds = [(fene, 0)]
        self.p3.bonds = [(angle, 0, 1)]
        self.p0p1.bonds = [[(fene, 1)], []]
        self.assertEqual(self.all_partcls.bonds,
                         [((fene, 1),), (), ((fene, 0),), ((angle, 0, 1),)])
        self.p0p1.bonds = []
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((angle, 0, 1),)])

        # the bonds are evaluated: particles 0 and 1 are 1 apart
        harmonic = espressomd.interactions.HarmonicBond(k=1., r_0=0.)
        self.system.bonded_inter.add(harmonic)
        self.all_partcls.bonds = []
        self.p0p1.bonds = [[(harmonic, 1)], []]
        self.assertAlmostEqual(
            self.system.analysis.energy()["bonded"], 0.5, delta=1e-10)
        self.all_partcls.bonds = []

    def test_bonds(self):

        fene = espressomd.interactions.FeneBond(k=1, d_r_max=1, r_0=1)
        self.system.bonded_inter.add(fene)

        # Setter

        # tuple
        b = (fene, 0)
        self.p2.bonds = b
        self.assertEqual(self.all_partcls.bonds, [(), (), ((fene, 0),), ()])

        # list
        self.all_partcls.bonds = []
        b = [fene, 0]
        self.p2.bonds = b
        self.assertEqual(self.all_partcls.bonds, [(), (), ((fene, 0),), ()])

        # nested list single
        self.all_partcls.bonds = []
        b = [[fene, 0]]
        self.p2.bonds = b
        self.assertEqual(self.all_partcls.bonds, [(), (), ((fene, 0),), ()])

        # nested list multi
        self.all_partcls.bonds = []
        b = [[fene, 0], [fene, 1]]
        self.p2.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0), (fene, 1)), ()])

        # nested tuple single
        self.all_partcls.bonds = []
        b = ((fene, 0),)
        self.p2.bonds = b
        self.assertEqual(self.all_partcls.bonds, [(), (), ((fene, 0),), ()])

        # nested tuple multi
        self.all_partcls.bonds = []
        b = ((fene, 0), (fene, 1))
        self.p2.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0), (fene, 1)), ()])

        # Add/Del bonds
        self.all_partcls.bonds = []
        self.system.bonds[fene].add((self.p2, 0))
        self.assertEqual(self.all_partcls.bonds, [(), (), ((fene, 0),), ()])
        self.system.bonds[fene].add((self.p2, 1))
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0), (fene, 1)), ()])
        self.system.bonds[fene].remove((self.p2, 1))
        self.assertEqual(self.all_partcls.bonds, [(), (), ((fene, 0),), ()])
        self.system.bonds[fene].remove((self.p2, 0))
        self.assertEqual(self.all_partcls.bonds, [(), (), (), ()])

        self.all_partcls.bonds = []
        self.system.bonds[fene].add((self.p2, 0))
        self.system.bonds[fene].add((self.p2, 1))
        self.p2.delete_all_bonds()
        self.assertEqual(self.all_partcls.bonds, [(), (), (), ()])

        # Slices

        # tuple for all
        self.all_partcls.bonds = []
        b = (fene, 0)
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((fene, 0),)])

        # list for all
        self.all_partcls.bonds = []
        b = [fene, 0]
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((fene, 0),)])

        # nested list single for all
        self.all_partcls.bonds = []
        b = [[fene, 0]]
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((fene, 0),)])

        # nested list multi for all
        self.all_partcls.bonds = []
        b = [[fene, 0], [fene, 1]]
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0), (fene, 1)), ((fene, 0), (fene, 1))])

        # tuples for each
        self.all_partcls.bonds = []
        b = (((fene, 0),), ((fene, 1),))
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((fene, 1),)])

        # lists for each
        self.all_partcls.bonds = []
        b = [[[fene, 0]], [[fene, 1]]]
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((fene, 1),)])

        # multi tuples for each
        self.all_partcls.bonds = []
        b = (((fene, 0), (fene, 1)), ((fene, 0), (fene, 1)))
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0), (fene, 1)), ((fene, 0), (fene, 1))])

        # multi lists for each
        self.all_partcls.bonds = []
        b = [[[fene, 0], [fene, 1]], [[fene, 0], [fene, 1]]]
        self.p2p3.bonds = b
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0), (fene, 1)), ((fene, 0), (fene, 1))])

        # Add/Del bonds (deprecated slice methods)
        self.all_partcls.bonds = []
        with self.assertWarns(FutureWarning):
            self.p2p3.add_bond((fene, 0))
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((fene, 0),)])
        with self.assertWarns(FutureWarning):
            self.p2p3.add_bond((fene, 1))
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0), (fene, 1)), ((fene, 0), (fene, 1))])
        with self.assertWarns(FutureWarning):
            self.p2p3.delete_bond((fene, 1))
        self.assertEqual(self.all_partcls.bonds,
                         [(), (), ((fene, 0),), ((fene, 0),)])
        with self.assertWarns(FutureWarning):
            self.p2p3.delete_bond((fene, 0))
        self.assertEqual(self.all_partcls.bonds, [(), (), (), ()])

        # adding a bond to an empty slice does nothing
        empty_slice = self.system.part.select(type=12345)
        self.assertEqual(len(empty_slice), 0)
        with self.assertWarns(FutureWarning):
            empty_slice.add_bond((fene, 0))
        self.assertEqual(self.all_partcls.bonds, [(), (), (), ()])

        b = [[[fene, 0], [fene, 1]], [[fene, 0], [fene, 1]]]
        self.p2p3.bonds = b
        self.all_partcls.delete_all_bonds()
        self.assertEqual(self.all_partcls.bonds, [(), (), (), ()])

    def test_bonds_malformed_lists(self):
        fene = espressomd.interactions.FeneBond(k=1, d_r_max=1, r_0=1)
        self.system.bonded_inter.add(fene)
        self.p2.bonds = [(fene, 0)]
        # the Python setter always sends consistent lists: check the
        # script interface directly
        with self.assertRaisesRegex(ValueError, "Every particle needs a list of bonds"):
            self.all_partcls.call_method(
                "set_param_parallel", name="bonds",
                all_bonds_ids=[[]], all_bonds_partner_ids=[[]])
        with self.assertRaisesRegex(ValueError, "Every bond needs a bond id and a list of partners"):
            self.all_partcls.call_method(
                "set_param_parallel", name="bonds",
                all_bonds_ids=[[fene._bond_id], [], [], []],
                all_bonds_partner_ids=[[], [], [], []])
        # the old bonds are kept
        self.assertEqual(self.all_partcls.bonds, [(), (), ((fene, 0),), ()])

    def test_bonds_slice_assignment_keeps_bond_owned_elsewhere(self):
        """
        Regression test: bulk-assigning bonds through a particle slice must
        only clear a bond whose *every* participant is part of that same
        reassignment. A bond whose owner lies outside the slice must
        survive, otherwise a bond that particle still needs would be
        silently deleted.
        """
        fene = espressomd.interactions.FeneBond(k=1, d_r_max=1, r_0=1)
        self.system.bonded_inter.add(fene)

        self.all_partcls.bonds = []
        self.system.bonds[fene].add((self.p0, self.p2.id))
        self.assertEqual(self.p0.bonds, ((fene, self.p2.id),))

        # p0 (the bond owner) is not part of this slice; only p2 (a
        # partner in that bond) and p3 are reassigned.
        self.p2p3.bonds = []
        self.assertEqual(self.p0.bonds, ((fene, self.p2.id),))

        # once the owner is included, the bond can be cleared normally
        self.all_partcls.bonds = []
        self.assertEqual(self.p0.bonds, ())

    @utx.skipIfMissingFeatures(["EXCLUSIONS"])
    def test_exclusions(self):

        def assert_exclusions_equal(B):
            A = self.all_partcls.exclusions
            self.assertEqual([x.tolist() for x in A], B)

        # Setter
        # int
        self.all_partcls.exclusions = []
        b = 1
        self.p2.exclusions = b
        assert_exclusions_equal([[], [2], [1], []])

        # single list
        self.all_partcls.exclusions = []
        b = [1]
        self.p2.exclusions = b
        assert_exclusions_equal([[], [2], [1], []])

        # tuple
        self.all_partcls.exclusions = []
        b = (0, 1)
        self.p2.exclusions = b
        assert_exclusions_equal([[2], [2], [0, 1], []])

        # list
        self.all_partcls.exclusions = []
        b = [0, 1]
        self.p2.exclusions = b
        assert_exclusions_equal([[2], [2], [0, 1], []])

        # Add/Del exclusions
        self.all_partcls.exclusions = []
        self.p2.add_exclusion(1)
        assert_exclusions_equal([[], [2], [1], []])
        self.p2.add_exclusion(0)
        assert_exclusions_equal([[2], [2], [1, 0], []])
        self.p2.delete_exclusion(0)
        assert_exclusions_equal([[], [2], [1], []])
        self.p2.delete_exclusion(1)
        assert_exclusions_equal([[], [], [], []])

        # Slices

        # single list for all
        self.all_partcls.exclusions = []
        b = [1]
        self.p2p3.exclusions = b
        assert_exclusions_equal([[], [2, 3], [1], [1]])

        # list for all
        self.all_partcls.exclusions = []
        b = [0, 1]
        self.p2p3.exclusions = b
        assert_exclusions_equal([[2, 3], [2, 3], [0, 1], [0, 1]])

        # single list for each
        self.all_partcls.exclusions = []
        b = [[0], [0]]
        self.p2p3.exclusions = b
        assert_exclusions_equal([[2, 3], [], [0], [0]])

        # multi list for each
        self.all_partcls.exclusions = []
        b = [[0, 1], [0, 1]]
        self.p2p3.exclusions = b
        assert_exclusions_equal([[2, 3], [2, 3], [0, 1], [0, 1]])

        # Add/Del exclusions
        self.all_partcls.exclusions = []
        self.p2p3.add_exclusion(1)
        assert_exclusions_equal([[], [2, 3], [1], [1]])
        self.p2p3.add_exclusion(0)
        assert_exclusions_equal([[2, 3], [2, 3], [1, 0], [1, 0]])
        self.p2p3.delete_exclusion(0)
        assert_exclusions_equal([[], [2, 3], [1], [1]])
        self.p2p3.delete_exclusion(1)
        assert_exclusions_equal([[], [], [], []])

    @utx.skipIfMissingFeatures("VIRTUAL_SITES_RELATIVE")
    def test_vs_relative(self):

        self.system.part.clear()
        p0 = self.system.part.add(pos=[0, 0, 0])
        self.system.part.add(pos=3 * [[0, 0, 0]])
        p0.vs_relative = [1, 1.0, (1.0, 1.0, 1.0, 1.0)]
        all_partcls = self.system.part.all()

        self.assertEqual(repr(all_partcls.vs_relative),
                         repr([[1, 1.0, np.array([1., 1., 1., 1.])],
                               [-1, 0.0, np.array([1., 0., 0., 0.])],
                               [-1, 0.0, np.array([1., 0., 0., 0.])],
                               [-1, 0.0, np.array([1., 0., 0., 0.])]]))

        all_partcls.vs_relative = [1, 1.0, (1.0, 1.0, 1.0, 1.0)]

        self.assertEqual(repr(all_partcls.vs_relative),
                         repr([[1, 1.0, np.array([1., 1., 1., 1.])],
                               [1, 1.0, np.array([1., 1., 1., 1.])],
                               [1, 1.0, np.array([1., 1., 1., 1.])],
                               [1, 1.0, np.array([1., 1., 1., 1.])]]))

        all_partcls.vs_relative = [[1, 1.0, (1.0, 1.0, 1.0, 1.0)],
                                   [1, 2.0, (1.0, 1.0, 1.0, 1.0)],
                                   [1, 3.0, (1.0, 1.0, 1.0, 1.0)],
                                   [1, 4.0, (1.0, 1.0, 1.0, 1.0)]]

        self.assertEqual(repr(all_partcls.vs_relative),
                         repr([[1, 1.0, np.array([1., 1., 1., 1.])],
                               [1, 2.0, np.array([1., 1., 1., 1.])],
                               [1, 3.0, np.array([1., 1., 1., 1.])],
                               [1, 4.0, np.array([1., 1., 1., 1.])]]))

    def test_multiadd(self):
        self.system.part.clear()
        positions = [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
        partcls_multiadd = self.system.part.add(pos=positions)
        for p in positions:
            self.system.part.add(pos=p)
        partcls_singleadd = self.system.part.by_ids(range(3, 6))
        np.testing.assert_allclose(
            np.copy(partcls_multiadd.pos), np.copy(partcls_singleadd.pos))

        with self.assertRaises(ValueError):
            self.system.part.add(pos=([1, 1, 1], [2, 2, 2]), type=0)
        with self.assertRaises(ValueError):
            self.system.part.add(pos=([1, 1, 1], [2, 2, 2]), type=(0, 1, 2))

        self.system.part.clear()
        p0, p1 = self.system.part.add(pos=([1, 1, 1], [2, 2, 2]), type=(0, 1))
        self.assertEqual(p0.type, 0)
        self.assertEqual(p1.type, 1)

    def test_multiadd_bond_to_later_particle(self):
        # a bond may refer to a particle created later in the same call
        self.system.part.clear()
        harmonic = espressomd.interactions.HarmonicBond(k=1., r_0=0.)
        self.system.bonded_inter.add(harmonic)
        p0, p1 = self.system.part.add(
            id=[0, 1], pos=[[0., 0., 0.], [1., 0., 0.]],
            bonds=[[(harmonic, 1)], []])
        self.assertEqual(p0.bonds, ((harmonic, 1),))
        self.assertEqual(p1.bonds, ())

    def test_empty(self):
        np.testing.assert_array_equal(
            self.system.part.by_ids([]).pos, np.empty(0))

    def test_len(self):
        self.assertEqual(len(self.system.part.by_ids([])), 0)
        self.assertEqual(len(self.system.part.by_ids([0])), 1)
        self.assertEqual(len(self.system.part.by_ids([0, 1, 2])), 3)

    @utx.skipIfMissingFeatures(["ELECTROSTATICS"])
    def test_charge_roundtrip_non_ascending(self):
        """Setting then reading .q on a non-ascending selection must
        preserve the selection order, not return pid-sorted values."""
        selection = [3, 1, 2]
        s = self.system.part.by_ids(selection)

        charges = [10., 20., 30.]
        s.q = charges
        # Setter wrote: pid3 -> 10, pid1 -> 20, pid2 -> 30.

        read_back = np.array(s.q)
        # Correct (order-preserving) result equals what we set, in the
        # same order as `selection`. The buggy getter sorts by pid and
        # returns [q(pid1), q(pid2), q(pid3)] = [20, 30, 10].
        np.testing.assert_array_almost_equal(
            read_back, charges,
            err_msg=f"selection={selection} returned {read_back.tolist()}, "
            f"expected {charges}")

        # Cross-check: per-particle reads define the truth.
        truth = [self.system.part.by_id(pid).q for pid in selection]
        np.testing.assert_array_almost_equal(read_back, truth)

    def test_pos_roundtrip_non_ascending(self):
        """Same round-trip check for the .pos special setter/getter."""
        selection = [3, 1, 2]
        s = self.system.part.by_ids(selection)

        positions = [[0.1, 0.2, 0.3],
                     [0.4, 0.5, 0.6],
                     [0.7, 0.8, 0.9]]
        s.pos = positions
        # Setter wrote: pid3 -> row0, pid1 -> row1, pid2 -> row2.

        read_back = np.array(s.pos)
        # Correct result preserves selection order; buggy getter returns
        # rows reordered by ascending pid (pid1, pid2, pid3).
        np.testing.assert_array_almost_equal(
            read_back, np.array(positions),
            err_msg=f"selection={selection} returned {read_back.tolist()}, "
            f"expected {positions}")

        truth = [self.system.part.by_id(pid).pos for pid in selection]
        np.testing.assert_array_almost_equal(read_back, truth)

    def test_non_existing_property(self):
        with self.assertRaises(AttributeError):
            self.all_partcls.thispropertydoesnotexist = 1.0


if __name__ == "__main__":
    ut.main()
