#
# Copyright (C) 2026 The ESPResSo project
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

import unittest as ut
import unittest_decorators as utx
import numpy as np
import espressomd
import espressomd.electrostatics
import espressomd.electrostatic_extensions


@utx.skipIfMissingFeatures(["P3M", "EXTERNAL_FORCES"])
class ForceReduction(ut.TestCase):
    """
    Repeated force calculations of a fixed configuration must give the same
    forces. The kernels scatter forces and P3M charges into per-thread
    replicas, which every reduction zeroes; stale replica entries would add
    the contributions of a previous force calculation to the next one.
    """
    system = espressomd.System(box_l=3 * [12.])
    system.time_step = 0.01
    system.cell_system.skin = 0.4

    def tearDown(self):
        self.system.electrostatics.clear()
        self.system.part.clear()
        self.system.non_bonded_inter[0, 0].lennard_jones.deactivate()

    def add_particles(self, n):
        pos = np.random.default_rng(42).uniform(0., 12., (n, 3))
        q = np.where(np.arange(n) % 2 == 0, 1., -1.)
        return self.system.part.add(pos=pos, q=q, fix=n * [3 * [True]])

    def check_repeated_forces(self, partcls, atol=1e-10):
        system = self.system
        system.integrator.run(0, recalc_forces=True)
        f_ref = np.copy(partcls.f)
        self.assertGreater(np.max(np.abs(f_ref)), 1e-3)
        # energy and pressure calculations in between force calculations
        for analysis in [lambda: None, system.analysis.energy,
                         system.analysis.pressure]:
            analysis()
            system.integrator.run(3)
            np.testing.assert_allclose(np.copy(partcls.f), f_ref,
                                       rtol=1e-10, atol=atol)

    def test_lj(self):
        self.system.non_bonded_inter[0, 0].lennard_jones.set_params(
            epsilon=1e-3, sigma=0.5, cutoff=1.5, shift="auto")
        partcls = self.add_particles(800)
        self.check_repeated_forces(partcls)
        # Verlet list rebuild with unchanged buffer extents
        partcls.pos = partcls.pos + 0.1
        self.check_repeated_forces(partcls)
        # reallocated force buffers
        self.add_particles(2)
        self.check_repeated_forces(self.system.part.all())

    def test_p3m(self):
        partcls = self.add_particles(216)
        self.system.electrostatics.solver = espressomd.electrostatics.P3M(
            prefactor=1., accuracy=1e-4, mesh=16, cao=5, r_cut=2.5,
            alpha=1.0, tune=False)
        self.check_repeated_forces(partcls)

    def test_icc(self):
        # ICC reduces its own forces within each force calculation
        system = self.system
        g = (np.arange(6) + 0.5) * 2.
        x, y = np.meshgrid(g, g)
        wall = np.stack((x.flatten(), y.flatten(), np.ones(36)), axis=-1)
        icc_partcls = system.part.add(
            pos=wall, q=np.where(np.arange(36) % 2 == 0, 1e-4, -1e-4),
            fix=36 * [3 * [True]])
        ions = system.part.add(pos=[[5., 6., 4.], [7., 6., 8.]], q=[1., -1.],
                               fix=2 * [3 * [True]])
        system.electrostatics.solver = espressomd.electrostatics.P3M(
            prefactor=1., accuracy=1e-4, mesh=16, cao=5, r_cut=2.5,
            alpha=1.0, tune=False, check_neutrality=False)
        system.electrostatics.extension = \
            espressomd.electrostatic_extensions.ICC(
                n_icc=36, first_id=icc_partcls.id[0],
                normals=36 * [[0., 0., 1.]], areas=np.full(36, 4.),
                epsilons=np.full(36, 10.), sigmas=np.zeros(36),
                convergence=1e-9, max_iterations=200, eps_out=1.,
                relaxation=0.75, ext_field=[0., 0., 0.])
        self.check_repeated_forces(ions, atol=1e-8)


if __name__ == "__main__":
    ut.main()
