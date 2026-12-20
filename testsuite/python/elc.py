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
import espressomd.electrostatics

import numpy as np
import itertools

TIME_STEP = 1e-100


class ELCTest:
    system = espressomd.System(box_l=[1.] * 3, time_step=TIME_STEP)
    system.cell_system.skin = 0.0

    def tearDown(self):
        self.system.part.clear()
        self.system.electrostatics.clear()

    def test_exceptions(self):
        p3m = espressomd.electrostatics.P3M(
            prefactor=1.,
            mesh=32,
            cao=5,
            accuracy=1e-3,
            **self.p3m_params
        )
        # constant potential can only be requested with dielectric interfaces
        with self.assertRaisesRegex(
                ValueError,
                "Parameter 'const_pot' requires a dielectric contrast"):
            espressomd.electrostatics.ELC(
                actor=p3m, gap_size=1., maxPWerror=1e-3, const_pot=True)
        with self.assertRaisesRegex(
                ValueError,
                "Parameter 'const_pot' must be True when 'pot_diff' is non-zero"):
            espressomd.electrostatics.ELC(
                actor=p3m, gap_size=1., maxPWerror=1e-3, pot_diff=1.)


@utx.skipIfMissingFeatures(["P3M"])
class ELCTestCPU(ELCTest, ut.TestCase):
    """
    The tests below use a dielectric contrast, which is only supported
    by the CPU variant.
    """

    p3m_params = {"gpu": False}
    rtol = 1e-7

    def test_finite_potential_drop(self):
        system = self.system

        GAP = np.array([0., 0., 3.])
        BOX_L = np.array(3 * [10.]) + GAP
        POTENTIAL_DIFFERENCE = -3.

        system.box_l = BOX_L

        p1 = system.part.add(pos=[0, 0, 1], q=+1)
        p2 = system.part.add(pos=[0, 0, 9], q=-1)

        p3m = espressomd.electrostatics.P3M(
            # zero is not allowed
            prefactor=1e-100,
            mesh=32,
            cao=5,
            accuracy=1e-3,
            **self.p3m_params
        )
        elc = espressomd.electrostatics.ELC(
            actor=p3m,
            gap_size=GAP[2],
            maxPWerror=1e-3,
            delta_mid_top=-1,
            delta_mid_bot=-1,
            const_pot=True,
            pot_diff=POTENTIAL_DIFFERENCE,
        )

        system.electrostatics.solver = elc

        # Calculated energy
        U_elc = system.analysis.energy()['coulomb']

        # Expected E-Field is voltage drop over the box
        E_expected = POTENTIAL_DIFFERENCE / (BOX_L[2] - GAP[2])
        # Expected potential is -E_expected * z, so
        U_expected = -E_expected * (p1.pos[2] * p1.q + p2.pos[2] * p2.q)

        system.integrator.run(0)

        self.assertAlmostEqual(U_elc, U_expected)
        self.assertAlmostEqual(p1.f[2] / p1.q, E_expected)
        self.assertAlmostEqual(p2.f[2] / p2.q, E_expected)

        # Check if error is thrown when particles enter the ELC gap
        # positive direction
        p1.pos = [BOX_L[0] / 2, BOX_L[1] / 2, BOX_L[2] - GAP[2] / 2]
        with self.assertRaises(Exception):
            self.system.analysis.energy()
        with self.assertRaisesRegex(Exception, 'entered ELC gap region'):
            self.system.integrator.run(2)
        # negative direction
        p1.pos = [BOX_L[0] / 2, BOX_L[1] / 2, -GAP[2] / 2]
        with self.assertRaises(Exception):
            self.system.analysis.energy()
        with self.assertRaisesRegex(Exception, 'entered ELC gap region'):
            self.system.integrator.run(2)

    def test_metallic_slit_pair_force(self):
        """
        Two charges between two ideal metallic walls. The forces are
        compared against the closed-form image series. Both charges
        are placed away from the mid-plane and separated laterally,
        which is where the images of the other charge contribute to
        the in-plane force.
        """
        system = self.system

        SLIT = 1.5
        GAP = 8.
        BOX_L = 10.
        PREFACTOR = 2.7

        system.box_l = [BOX_L, BOX_L, SLIT + GAP]

        def image_series_force(z1, z2, r, q1, q2, n_max=20000):
            """
            Force on charge ``q1`` at ``(0, 0, z1)`` exerted by charge ``q2``
            at ``(r, 0, z2)`` and by the images of both charges.
            """
            n = np.arange(-n_max, n_max + 1)
            # charge 2 and its images, seen from charge 1 at lateral distance r
            charges = [np.full(n.shape, q2), np.full(n.shape, -q2)]
            heights = [z2 + 2. * n * SLIT, -z2 + 2. * n * SLIT]
            lateral = [np.full(n.shape, -r), np.full(n.shape, -r)]
            # images of charge 1 itself (the n = 0 term is the charge itself)
            m = n[n != 0]
            charges += [np.full(m.shape, q1), np.full(n.shape, -q1)]
            heights += [z1 + 2. * m * SLIT, -z1 + 2. * n * SLIT]
            lateral += [np.zeros(m.shape), np.zeros(n.shape)]
            charges = np.concatenate(charges)
            lateral = np.concatenate(lateral)
            normal = z1 - np.concatenate(heights)
            dist_inv3 = (lateral**2 + normal**2)**-1.5
            return PREFACTOR * q1 * np.array(
                [np.sum(charges * lateral * dist_inv3), 0.,
                 np.sum(charges * normal * dist_inv3)])

        centre = np.array([BOX_L / 2., BOX_L / 2., 0.])
        p1 = system.part.add(pos=centre + [0., 0., SLIT / 2.], q=1.)
        p2 = system.part.add(pos=centre + [1., 0., SLIT / 2.], q=-1.)

        p3m = espressomd.electrostatics.P3M(
            prefactor=PREFACTOR,
            mesh=32,
            cao=7,
            accuracy=1e-7,
            **self.p3m_params
        )
        elc = espressomd.electrostatics.ELC(
            actor=p3m,
            gap_size=GAP,
            maxPWerror=1e-7,
            delta_mid_top=-1,
            delta_mid_bot=-1,
            const_pot=True,
            pot_diff=0,
        )

        system.electrostatics.solver = elc

        for z1, z2, r in [(0.75, 0.75, 2.0), (0.6, 0.6, 2.0), (0.6, 0.6, 1.0),
                          (0.9, 0.6, 1.2), (0.3, 0.3, 1.0), (1.2, 0.3, 1.5)]:
            for q in [1., 2.]:
                with self.subTest(z1=z1, z2=z2, r=r, q=q):
                    p1.pos = centre + [0., 0., z1]
                    p2.pos = centre + [r, 0., z2]
                    p1.q = +q
                    p2.q = -q
                    system.integrator.run(0, recalc_forces=True)
                    ref_f1 = image_series_force(z1, z2, +r, +q, -q)
                    ref_f2 = image_series_force(z2, z1, -r, -q, +q)
                    np.testing.assert_allclose(
                        np.copy(p1.f), ref_f1, rtol=1e-3, atol=1e-6)
                    np.testing.assert_allclose(
                        np.copy(p2.f), ref_f2, rtol=1e-3, atol=1e-6)

    def test_dielectric_contrast_repeated_evaluation(self):
        """
        Forces and energies with a dielectric contrast must not depend on
        earlier evaluations: the image charge assignment must start from
        a clean mesh every time.
        """
        system = self.system
        system.box_l = [10., 10., 12.]
        rng = np.random.default_rng(seed=42)
        n_part = 20
        pos = rng.uniform([0., 0., 0.1], [10., 10., 9.9], (n_part, 3))
        # place charges in the image layers next to both walls
        pos[:4, 2] = [0.2, 0.4, 9.6, 9.8]
        partcls = system.part.add(pos=pos, q=np.tile([1., -1.], n_part // 2))

        for kwargs in ({"delta_mid_top": -0.5, "delta_mid_bot": -0.5},
                       {"delta_mid_top": -1., "delta_mid_bot": -1.,
                        "const_pot": True, "pot_diff": 1.}):
            with self.subTest(**kwargs):
                p3m = espressomd.electrostatics.P3M(
                    prefactor=1., mesh=[32, 32, 32], cao=6, r_cut=1.5,
                    alpha=2.5, accuracy=1e-5, tune=False, **self.p3m_params)
                elc = espressomd.electrostatics.ELC(
                    actor=p3m, gap_size=2., maxPWerror=1e-5, **kwargs)
                system.electrostatics.solver = elc
                ref_forces = None
                ref_energy = None
                for _ in range(3):
                    system.integrator.run(0, recalc_forces=True)
                    forces = np.copy(partcls.f)
                    energy = system.analysis.energy()["coulomb"]
                    if ref_forces is None:
                        ref_forces = forces
                        ref_energy = energy
                    np.testing.assert_allclose(
                        forces, ref_forces, rtol=0., atol=1e-10)
                    np.testing.assert_allclose(
                        energy, ref_energy, rtol=0., atol=1e-10)
                system.electrostatics.clear()

    def test_elc_p3m_madelung(self):
        system = self.system

        n_pairs = 6

        BOX_L = 2 * n_pairs
        ELC_GAP = 0.4 * BOX_L
        system.box_l = [BOX_L, BOX_L, BOX_L + ELC_GAP]

        for j, k, l in itertools.product(range(2 * n_pairs), repeat=3):
            system.part.add(pos=[j + 0.5, k + 0.5, l + 0.5],
                            q=(-1)**(j + k + l))

        p3m = espressomd.electrostatics.P3M(
            prefactor=1,
            mesh=[60, 60, 84],
            cao=7,
            r_cut=3.314,
            alpha=1.18,
            accuracy=3e-7,
            tune=False,
            **self.p3m_params
        )
        elc = espressomd.electrostatics.ELC(
            actor=p3m,
            gap_size=ELC_GAP,
            maxPWerror=3e-7,
            delta_mid_top=-1,
            delta_mid_bot=-1,
            const_pot=True,
            pot_diff=0,
        )

        system.electrostatics.solver = elc

        MADELUNG = -1.74756459463318219
        U_expected = MADELUNG

        U_elc = 2. * \
            system.analysis.energy()['coulomb'] / len(system.part.all())

        np.testing.assert_allclose(U_elc, U_expected, atol=0., rtol=1e-6)


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["P3M"])
class ELCTestGPU(ELCTest, ut.TestCase):
    p3m_params = {"gpu": True}
    rtol = 1e-7
    system = ELCTest.system

    def tearDown(self):
        self.system.part.clear()
        self.system.electrostatics.clear()

    def test_dielectric_contrast_unsupported(self):
        p3m = espressomd.electrostatics.P3M(
            prefactor=1., mesh=32, cao=5, accuracy=1e-3, gpu=True)
        for kwargs in ({"delta_mid_bot": -1., "delta_mid_top": -1.,
                        "const_pot": True},
                       {"delta_mid_bot": 0.5}):
            with self.subTest(**kwargs):
                with self.assertRaisesRegex(
                        RuntimeError, "ELC with a dielectric contrast is not "
                        "supported by the GPU variant of P3M"):
                    espressomd.electrostatics.ELC(
                        actor=p3m, gap_size=1., maxPWerror=1e-3, **kwargs)

    def test_without_dielectric_contrast(self):
        """Plain ELC (no dielectric contrast) is available on the GPU."""
        p3m = espressomd.electrostatics.P3M(
            prefactor=1., mesh=32, cao=5, accuracy=1e-3, gpu=True)
        elc = espressomd.electrostatics.ELC(
            actor=p3m, gap_size=1., maxPWerror=1e-3)
        self.assertFalse(elc.const_pot)


if __name__ == "__main__":
    ut.main()
