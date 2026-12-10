/*
 * Copyright (C) 2011-2026 The ESPResSo project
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

#pragma once

#include <config/config.hpp>

#ifdef ESPRESSO_COLLISION_DETECTION

#include "CollisionPair.hpp"

#include "BoxGeometry.hpp"
#include "Particle.hpp"
#include "bonds.hpp"
#include "cell_system/CellStructure.hpp"
#include "communication.hpp"
#include "virtual_sites.hpp"

#include <utils/Vector.hpp>
#include <utils/mpi/gather_buffer.hpp>

#include <boost/mpi/collectives.hpp>
#include <boost/serialization/utility.hpp>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace CollisionDetection {

inline auto &get_part(CellStructure &cell_structure, int id) {
  auto const p = cell_structure.get_local_particle(id);

  if (not p) {
    throw std::runtime_error("Could not handle collision because particle " +
                             std::to_string(id) + " was not found.");
  }

  return *p;
}

#ifdef ESPRESSO_VIRTUAL_SITES_RELATIVE
inline void place_vs_and_relate_to_particle(
    CellStructure &cell_structure, BoxGeometry const &box_geo,
    int const part_type_vs, double const min_global_cut,
    int const current_vs_pid, Utils::Vector3d const &pos, int const relate_to) {
  Particle new_part;
  new_part.id() = current_vs_pid;
  new_part.pos() = pos;
  auto p_vs = cell_structure.add_particle(std::move(new_part));
  vs_relate_to(*p_vs, get_part(cell_structure, relate_to), box_geo,
               min_global_cut);
  p_vs->type() = part_type_vs;
}
#endif // ESPRESSO_VIRTUAL_SITES_RELATIVE

inline auto gather_collision_queue(std::vector<CollisionPair> const &local) {
  auto global = local;
  Utils::Mpi::all_gather_buffer(global, ::comm_cart);
  return global;
}

/**
 * @brief Create bonds that were recorded on some ranks only.
 *
 * The bonds recorded locally are gathered and broadcast, so that
 * @ref ::add_bond() stores every bond on the ranks of all its participants.
 * Collective: must be called on all ranks, also those without bonds.
 *
 * @param system     The system.
 * @param new_bonds  Bonds recorded on this rank; on return, the bonds of
 *                   all ranks.
 */
inline void add_bonds_on_all_ranks(System::System &system,
                                   std::vector<BondValue> &new_bonds) {
  ::sync_bond_values(new_bonds, ::comm_cart);
  for (auto const &[bond_id, particle_ids] : new_bonds) {
    ::add_bond(system, bond_id, particle_ids);
  }
}

/**
 * @brief Gather the local collision queues into the global queue.
 *
 * A new bond must be stored on every rank where one of its participants
 * resides, while a collision across a rank boundary may be queued on only
 * one of the ranks, or on both. Each pair is ordered as (smaller id, larger
 * id) and duplicates are removed, so that exactly one bond is created per
 * colliding pair, owned by the particle with the smaller id.
 *
 * Collective: must be called on all ranks.
 *
 * @param[in] collision_queue  Local queue.
 * @return The global collision queue, identical on all ranks.
 */
inline auto
make_global_collision_queue(std::vector<CollisionPair> const &collision_queue) {
  auto global_queue = gather_collision_queue(collision_queue);
  for (auto &c : global_queue) {
    if (c.first > c.second) {
      std::swap(c.first, c.second);
    }
  }
  std::ranges::sort(global_queue);
  auto const [first, last] = std::ranges::unique(global_queue);
  global_queue.erase(first, last);
  return global_queue;
}

/**
 * @brief Bind the centers of the colliding particles.
 *
 * The bond is also registered in the flat bond lists of the rank where its
 * owner is a non-ghost particle, which avoids rebuilding these lists. This
 * matches the rank that evaluates the bond after the next rebuild.
 *
 * Collective: must be called on all ranks with the same queue.
 *
 * @param[in] global_queue  Queue from @ref make_global_collision_queue().
 * @param[in,out] system    System whose bonds are updated.
 * @param[in] bond_id       Bonded interaction used to bind the centers.
 */
inline void add_bind_centers(std::vector<CollisionPair> const &global_queue,
                             System::System &system, int bond_id) {
  auto &cell_structure = *system.cell_structure;
  for (auto const &c : global_queue) {
    // bond list on all ranks: the same single bond, owned by c.first
    ::add_bond(system, bond_id, {c.first, c.second});
    // local list for this step: only the rank where c.first is a real
    // (non-ghost) particle adds it
    if (cell_structure.get_non_ghost_particle(c.first)) {
      cell_structure.add_new_bond(bond_id, {c.first, c.second});
    }
  }
}

} // namespace CollisionDetection

#endif // ESPRESSO_COLLISION_DETECTION
