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
#

import unittest as ut
import unittest_decorators as utx
import numpy as np
import espressomd
import espressomd.interactions


@utx.skipIfMissingFeatures(["LENNARD_JONES"])
class ParticleIdChurn(ut.TestCase):
    """
    Remove particles and add new ones with large or reused ids between
    integrations, so that the number of particles per rank and the maximal
    particle id grow and shrink, and check the forces against a brute-force
    calculation.
    """
    system = espressomd.System(box_l=3 * [12.])
    system.time_step = 0.01
    system.cell_system.skin = 0.3
    rng = np.random.default_rng(42)
    lj = dict(epsilon=1., sigma=1., cutoff=2.5)
    k_bond = 5.
    r0_bond = 1.2

    def reference_forces(self, bonds):
        p = self.system.part.all()
        ids, pos = p.id, p.pos
        box = np.copy(self.system.box_l)
        index = {pid: i for i, pid in enumerate(ids)}
        d = pos[:, None, :] - pos[None, :, :]
        d -= box * np.round(d / box)
        r2 = np.sum(d**2, axis=-1)
        np.fill_diagonal(r2, np.inf)
        s6 = np.where(r2 < self.lj["cutoff"]**2, 1. / r2**3, 0.)
        f = np.sum((24. * (2. * s6**2 - s6) / r2)[:, :, None] * d, axis=1)
        for a, b in bonds:
            v = d[index[a], index[b]]
            r = np.linalg.norm(v)
            fb = -self.k_bond * (r - self.r0_bond) * v / r
            f[index[a]] += fb
            f[index[b]] -= fb
        return ids, f

    def check_forces(self, bonds):
        ids, f_ref = self.reference_forces(bonds)
        f = self.system.part.by_ids(ids).f
        np.testing.assert_allclose(f, f_ref, rtol=0., atol=1e-8)

    def test(self):
        system = self.system
        system.non_bonded_inter[0, 0].lennard_jones.set_params(
            shift="auto", **self.lj)
        harmonic = espressomd.interactions.HarmonicBond(
            k=self.k_bond, r_0=self.r0_bond)
        system.bonded_inter.add(harmonic)
        # jittered lattice, shifted as a whole before every round,
        # so that all particles change their cell and most their rank
        sites = 1.2 * np.array(np.meshgrid(*(3 * [np.arange(10)]),
                                           indexing="ij")).reshape(3, -1).T
        n = len(sites)

        def lattice_pos(k, offset):
            return sites[k] + offset + 0.05 * self.rng.random((len(k), 3))

        site_pid = 7 * self.rng.permutation(n)
        system.part.add(id=site_pid, pos=sites)
        bonds = []
        next_large_id = 10**5
        for i in range(6):
            offset = 12. * self.rng.random(3)
            system.part.by_ids(site_pid).pos = lattice_pos(
                np.arange(n), offset)
            system.integrator.run(2)
            self.check_forces(bonds)
            # remove particles: random ones, and all large ids every 3rd round
            chosen = self.rng.choice(n, size=150, replace=False)
            if i % 3 == 2:
                chosen = np.union1d(chosen, np.flatnonzero(site_pid >= 10**5))
            removed = set(site_pid[chosen])
            for pid in site_pid[chosen]:
                system.part.by_id(pid).remove()
            bonds = [b for b in bonds if not removed.intersection(b)]
            # add new particles at the free sites: large ids or reused ids
            if i % 2 == 0:
                new_ids = next_large_id + 10 * np.arange(len(chosen))
                next_large_id = new_ids[-1] + 10**4
            else:
                new_ids = np.array(sorted(removed))
            system.part.add(id=new_ids, pos=lattice_pos(chosen, offset))
            site_pid[chosen] = new_ids
            # bond some new particles to their lattice neighbor
            for k in chosen[::5]:
                partner = site_pid[(k + 1) % n]
                system.part.by_id(site_pid[k]).add_bond((harmonic, partner))
                bonds.append((site_pid[k], partner))
            system.integrator.run(0)
            self.check_forces(bonds)


if __name__ == "__main__":
    ut.main()
