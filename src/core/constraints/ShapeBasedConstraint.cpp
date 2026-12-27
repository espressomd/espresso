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

#include "ShapeBasedConstraint.hpp"

#include "BoxGeometry.hpp"
#include "Observable_stat.hpp"
#include "bonded_interactions/bonded_interaction_data.hpp"
#include "communication.hpp"
#include "config/config.hpp"
#include "dpd.hpp"
#include "energy_inline.hpp"
#include "errorhandling.hpp"
#include "forces_inline.hpp"
#include "nonbonded_interactions/nonbonded_interaction_data.hpp"
#include "system/System.hpp"
#include "thermostat.hpp"

#include <utils/Vector.hpp>

#include <boost/mpi/collectives.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>

namespace Constraints {
/** Check if a non-bonded interaction is defined */
static bool is_active(IA_parameters const &data) {
  return data.max_cut != inactive_cutoff;
}

/**
 * @brief Distance of a particle to a shape.
 *
 * A shape with rank-local data (@ref Shapes::VoxelMask) throws on the rank
 * that cannot compute the distance, e.g. for a particle beyond the halo in
 * a non-periodic direction. The error is queued as a runtime error, which
 * all ranks raise, instead of leaving the particle loop on one rank only.
 *
 * @return whether @p dist and @p vec were computed.
 */
static bool calculate_dist(Shapes::Shape const &shape, Particle const &p,
                           Utils::Vector3d const &folded_pos, double &dist,
                           Utils::Vector3d &vec) {
  try {
    shape.calculate_dist(folded_pos, dist, vec);
  } catch (std::exception const &err) {
    runtimeErrorMsg() << "Constraint: cannot compute the distance of "
                      << "particle " << p.id() << ": " << err.what();
    return false;
  }
  return true;
}

void ShapeBasedConstraint::set_type(int type) {
  part_rep.type() = type;
  m_system.lock()->nonbonded_ias->make_particle_type_exist(type);
}

IA_parameters const &ShapeBasedConstraint::get_ia_param(int type) const {
  return m_system.lock()->nonbonded_ias->get_ia_param(type, part_rep.type());
}

void ShapeBasedConstraint::on_integration_start() {
  // shapes with rank-local data reload it if it is stale
  m_shape->on_local_geometry_change();
  check_distance_reach();
}

void ShapeBasedConstraint::check_distance_reach() const {
  auto const reach = m_shape->local_distance_reach();
  auto const type = part_rep.type();
  if (std::isinf(reach) or type < 0) {
    return;
  }
  auto const system = m_system.lock();
  auto const &nonbonded_ias = *system->nonbonded_ias;
  auto max_cutoff = 0.;
  auto any_active = false;
  for (int i = 0; i <= nonbonded_ias.get_max_seen_particle_type(); ++i) {
    auto const &ia_params = nonbonded_ias.get_ia_param(i, type);
    if (is_active(ia_params)) {
      any_active = true;
      max_cutoff = std::max(max_cutoff, ia_params.max_cut);
    }
  }
  auto const &cell_structure = *system->cell_structure;
  auto const skin = cell_structure.is_verlet_skin_set()
                        ? cell_structure.get_verlet_skin()
                        : 0.;
  // a particle moves up to skin / 2 beyond the local box before resorting
  if (any_active and reach < max_cutoff + skin / 2.) {
    std::ostringstream msg;
    msg << "The shape halo is too small for the interactions with particle "
        << "type " << type
        << ": need halo * voxel_size >= max_cutoff + skin / 2, "
        << "got halo * voxel_size = " << reach
        << ", max_cutoff + skin / 2 = " << max_cutoff + skin / 2.
        << " (max_cutoff=" << max_cutoff << ", skin=" << skin << ")";
    throw std::runtime_error(msg.str());
  }
}

Utils::Vector3d ShapeBasedConstraint::total_force() const {
  return all_reduce(comm_cart, m_local_force, std::plus<>());
}

double ShapeBasedConstraint::total_normal_force() const {
  return all_reduce(comm_cart, m_outer_normal_force, std::plus<double>());
}

double ShapeBasedConstraint::min_dist(BoxGeometry const &box_geo,
                                      ParticleRange const &particles) const {
  auto global_mindist = std::numeric_limits<double>::infinity();
  // an error on this rank is thrown after the collective reduction
  std::string error;

  auto const local_mindist = std::accumulate(
      particles.begin(), particles.end(),
      std::numeric_limits<double>::infinity(),
      [this, &box_geo, &error](double acc, Particle const &p) {
        auto const &ia_params = get_ia_param(p.type());
        if (is_active(ia_params) and error.empty()) {
          double dist;
          Utils::Vector3d vec;
          try {
            m_shape->calculate_dist(box_geo.folded_position(p.pos()), dist,
                                    vec);
            acc = std::min(acc, dist);
          } catch (std::exception const &err) {
            error = "Constraint: cannot compute the distance of particle " +
                    std::to_string(p.id()) + ": " + err.what();
          }
        }
        return acc;
      });
  boost::mpi::reduce(comm_cart, local_mindist, global_mindist,
                     boost::mpi::minimum<double>(), 0);
  if (not error.empty()) {
    throw std::runtime_error(error);
  }
  return global_mindist;
}

ParticleForce ShapeBasedConstraint::force(Particle const &p,
                                          Utils::Vector3d const &folded_pos,
                                          double) {
  ParticleForce pf{};
  auto const &ia_params = get_ia_param(p.type());

  if (is_active(ia_params)) {
    double dist = 0.;
    Utils::Vector3d dist_vec;
    if (not calculate_dist(*m_shape, p, folded_pos, dist, dist_vec)) {
      return pf;
    }
    auto &system = *m_system.lock();
    auto const coulomb_kernel = system.coulomb.pair_force_kernel();

#ifdef ESPRESSO_DPD
    Utils::Vector3d dpd_force{};
#endif
    Utils::Vector3d outer_normal_vec{};

    if (dist > 0) {
      outer_normal_vec = -dist_vec / dist;
      pf.f = calc_central_radial_force(ia_params, dist_vec, dist);
#ifdef ESPRESSO_THOLE
      pf.f += thole_pair_force(p, part_rep, ia_params, dist_vec, dist,
                               *system.bonded_ias, get_ptr(coulomb_kernel));
#endif
      pf += calc_non_central_force(p, part_rep, ia_params, dist_vec, dist);

#ifdef ESPRESSO_DPD
      if (system.thermostat->thermo_switch & THERMO_DPD) {
        dpd_force = dpd_pair_force(p.pos(), p.v(), p.id(), part_rep.pos(),
                                   part_rep.v(), part_rep.id(),
                                   *system.thermostat->dpd, *system.box_geo,
                                   ia_params, dist_vec, dist, dist * dist);
        // Additional use of DPD here requires counter increase
        system.thermostat->dpd->rng_increment();
      }
#endif
    } else if (m_penetrable && (dist <= 0)) {
      if ((!m_only_positive) && (dist < 0)) {
        pf.f = calc_central_radial_force(ia_params, dist_vec, -dist);
#ifdef ESPRESSO_THOLE
        pf.f += thole_pair_force(p, part_rep, ia_params, dist_vec, -dist,
                                 *system.bonded_ias, get_ptr(coulomb_kernel));
#endif
        pf += calc_non_central_force(p, part_rep, ia_params, dist_vec, -dist);

#ifdef ESPRESSO_DPD
        if (system.thermostat->thermo_switch & THERMO_DPD) {
          dpd_force = dpd_pair_force(p.pos(), p.v(), p.id(), part_rep.pos(),
                                     part_rep.v(), part_rep.id(),
                                     *system.thermostat->dpd, *system.box_geo,
                                     ia_params, dist_vec, dist, dist * dist);
          // Additional use of DPD here requires counter increase
          system.thermostat->dpd->rng_increment();
        }
#endif
      }
    } else {
      runtimeErrorMsg() << "Constraint violated by particle " << p.id()
                        << " dist " << dist;
    }

#ifdef ESPRESSO_ROTATION
    part_rep.torque() += calc_opposing_force(pf, dist_vec).torque;
#endif
#ifdef ESPRESSO_DPD
    pf.f += dpd_force;
#endif
    m_local_force -= pf.f;
    m_outer_normal_force -= outer_normal_vec * pf.f;
  }
  return pf;
}

void ShapeBasedConstraint::add_energy(const Particle &p,
                                      const Utils::Vector3d &folded_pos, double,
                                      Observable_stat &obs_energy) const {
  double energy = 0.0;
  auto const &ia_params = get_ia_param(p.type());

  if (is_active(ia_params)) {
    auto &system = *m_system.lock();
    auto const coulomb_kernel = system.coulomb.pair_energy_kernel();
    double dist = 0.0;
    Utils::Vector3d vec;
    auto run_kernel = false;
    if (not calculate_dist(*m_shape, p, folded_pos, dist, vec)) {
      // the error is queued, the energy stays zero
    } else if (dist > 0.) {
      run_kernel = true;
    } else if (dist <= 0. and m_penetrable) {
      if (!m_only_positive and dist < 0.) {
        run_kernel = true;
        dist *= -1.;
      }
    } else {
      runtimeErrorMsg() << "Constraint violated by particle " << p.id();
    }
    if (run_kernel) {
      energy = calc_non_bonded_pair_energy(p, part_rep, ia_params, vec, dist,
                                           *system.bonded_ias, system.coulomb,
                                           get_ptr(coulomb_kernel));
    }
  }
  // NOLINTNEXTLINE(clang-analyzer-cplusplus.NewDeleteLeaks)
  if (part_rep.type() >= 0) {
    obs_energy.add_non_bonded_contribution(
        p.type(), part_rep.type(), p.mol_id(), part_rep.mol_id(), energy);
  }
}
} // namespace Constraints
