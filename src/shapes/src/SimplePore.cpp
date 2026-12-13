/*
 * Copyright (C) 2010-2026 The ESPResSo project
 *
 * This file is part of ESPResSo.
 *
 * ESPResSo is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * ESPResSo is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <shapes/SimplePore.hpp>

#include <utils/Vector.hpp>
#include <utils/math/sqr.hpp>

#include <cassert>
#include <cmath>
#include <utility>

namespace Shapes {
/**
 * @brief Calculate the distance function in the coordinates of the cylinder.
 *
 * @param r Distance from the cylinder axis.
 * @param z Distance from the center along the axis.
 *
 * @returns The distance vector from the surface in the cylinder system.
 */
std::pair<double, double> SimplePore::dist_half_pore(double r, double z) const {
  assert(z >= 0.0);
  assert(r >= 0.0);

  /*
   * We have to find the line that splits area (1), where r determines
   * the distance, from area (2), where z determines the distance.
   * In area (3) we have to consider z and r to determine the distance.
   * The line that separates area (1) from area (2) has parametric equation
   * @f$ r = c_z + c_r - z @f$.
   *
   *          |       .  ^ r
   *          | (2) .    |
   *          |   .      |
   *  ........|..  (1)   |
   *     ^    \ :        |
   *     |     \_________|
   * c_r | (3)  :        |
   *     |      :<------>|
   *     v      :  c_z   |
   * z <-----------------+
   */

  if ((z <= c_z) && (r <= (c_z + c_r - z))) {
    /* Cylinder section, inner, area (1) */
    return {m_rad - r, 0};
  }
  if (((z >= c_z) && (r >= c_r)) || ((z <= c_z) && (r > (c_z + c_r - z)))) {
    /* Wall section and outer cylinder, area (2) */
    return {0, m_half_length - z};
  }
  /* Smoothing area (3) */
  /* Vector to center of torus segment */
  auto const dr = c_r - r;
  auto const dz = c_z - z;

  /* Rescale to surface */
  auto const d = std::sqrt(dr * dr + dz * dz);
  auto const fac = (d - m_smoothing_rad) / d;

  return {fac * dr, fac * dz};
}

void SimplePore::calculate_dist(const Utils::Vector3d &pos, double &dist,
                                Utils::Vector3d &vec) const {
  /* Coordinate transform to cylinder coords
     with origin at m_center. */
  auto const c_dist = pos - m_center;
  auto const z = e_z * c_dist;
  auto const r_vec = c_dist - z * e_z;
  auto const r = r_vec.norm();

  /* If exactly on the axis, chose e_r orthogonal
     to e_z. */
  auto const e_r = (r == 0.) ? e_r_axis : r_vec / r;

  /* The pore has mirror symmetry in z with regard to
     the center in the {r,z} system. We calculate always
     for the z > 0 case, and flip the result if appropriate. */
  auto [dr, dz] = dist_half_pore(r, std::abs(z));

  /* The point lies in the solid, unless it is inside the pore, beyond the
     pore mouth, or in the corner region between the wall and the torus. */
  auto const z_abs = std::abs(z);
  auto const in_torus_corner = r < c_r and z_abs > c_z and
                               Utils::sqr(r - c_r) + Utils::sqr(z_abs - c_z) >
                                   Utils::sqr(m_smoothing_rad);
  auto const side =
      (r <= m_rad or z_abs >= m_half_length or in_torus_corner) ? 1. : -1.;

  if (z <= 0.0) {
    dz *= -1;
  }

  dist = std::sqrt(dr * dr + dz * dz) * side;
  vec = -dr * e_r - dz * e_z;
}
} // namespace Shapes
