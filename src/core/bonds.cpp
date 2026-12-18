/*
 * Copyright (C) 2025-2026 The ESPResSo project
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

#include "bonds.hpp"

#include "BondTable.hpp"
#include "Particle.hpp"
#include "bonded_interactions/bonded_interaction_data.hpp"
#include "cell_system/CellStructure.hpp"
#include "communication.hpp"
#include "system/System.hpp"

#include <utils/mpi/gather_buffer.hpp>

#include <boost/mpi/collectives/all_reduce.hpp>
#include <boost/mpi/collectives/broadcast.hpp>
#include <boost/mpi/operations.hpp>
#include <boost/serialization/utility.hpp>
#include <boost/serialization/vector.hpp>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <iterator>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
/** @brief The particle with id @p pid, if it resides on this rank, i.e. is
 *  stored here and is not a ghost. */
Particle *non_ghost_particle(System::System const &system, int pid) {
  if (pid < 0) {
    return nullptr;
  }
  return system.cell_structure->get_non_ghost_particle(pid);
}

/** @brief The distinct participants of a bond residing on this rank. */
std::vector<int> local_participants(System::System const &system,
                                    std::span<const int> particle_ids) {
  std::vector<int> pids;
  for (auto it = particle_ids.begin(); it != particle_ids.end(); ++it) {
    if (std::find(particle_ids.begin(), it, *it) == it and
        non_ghost_particle(system, *it) != nullptr) {
      pids.push_back(*it);
    }
  }
  return pids;
}

std::string format_ids(std::span<const int> ids) {
  std::string out = "[";
  for (std::size_t i = 0u; i < ids.size(); ++i) {
    out += ((i == 0u) ? "" : ", ") + std::to_string(ids[i]);
  }
  return out + "]";
}

/**
 * @brief Whether @p particle_ids[0] owns exactly this bond.
 * Collective: only the rank where the owner resides knows the answer.
 */
bool owns_bond(System::System const &system, int bond_id,
               std::span<const int> particle_ids) {
  auto const local =
      non_ghost_particle(system, particle_ids[0]) != nullptr and
      system.cell_structure->bond_table().contains(bond_id, particle_ids);
  return boost::mpi::all_reduce(::comm_cart, local, std::logical_or<>());
}

void check_not_empty(std::span<const int> particle_ids) {
  if (particle_ids.empty()) {
    throw std::invalid_argument("At least one particle is required");
  }
}

/**
 * @brief Check that no bond appears twice in a batch, since a bond is
 * stored at most once. Needs no communication.
 * @throw std::runtime_error naming the first repeated bond.
 */
void check_no_bond_twice(std::span<BondView const> bonds) {
  std::vector<BondView> sorted(bonds.begin(), bonds.end());
  std::ranges::sort(sorted, [](BondView const &a, BondView const &b) {
    return a.bond_id() != b.bond_id() ? a.bond_id() < b.bond_id()
                                      : std::ranges::lexicographical_compare(
                                            a.particle_ids(), b.particle_ids());
  });
  auto const twice = std::ranges::adjacent_find(
      sorted, [](BondView const &a, BondView const &b) {
        return a.matches(b.bond_id(), b.particle_ids());
      });
  if (twice != sorted.end()) {
    throw std::runtime_error(
        "Bond " + std::to_string(twice->bond_id()) + " with partners " +
        format_ids(twice->partner_ids()) + " appears twice for particle " +
        std::to_string(twice->owner_id()));
  }
}
} // namespace

void add_bond(System::System &system, int bond_id,
              std::span<const int> particle_ids) {
  system.cell_structure->bond_table().add(
      bond_id, particle_ids, local_participants(system, particle_ids));
}

void remove_bond(System::System &system, int bond_id,
                 std::span<const int> particle_ids) {
  system.cell_structure->bond_table().remove(bond_id, particle_ids);
}

void remove_owned_bonds(System::System &system, std::span<const int> pids) {
  auto &bond_table = system.cell_structure->bond_table();
  for (auto const pid : pids) {
    bond_table.remove_bonds_of_if(
        pid, [pid](BondView const &bond) { return bond.owner_id() == pid; });
  }
}

void replace_owned_bonds(
    System::System &system, std::span<const int> pids,
    std::span<const std::vector<int>> bond_ids,
    std::span<const std::vector<std::vector<int>>> partner_ids) {
  if (bond_ids.size() != pids.size() or partner_ids.size() != pids.size()) {
    throw std::invalid_argument("Every particle needs a list of bonds");
  }
  // the participants of every new bond, owner first
  std::vector<std::pair<int, std::vector<int>>> new_bonds;
  std::vector<int> all_ids(pids.begin(), pids.end());
  for (std::size_t i = 0u; i < pids.size(); ++i) {
    if (bond_ids[i].size() != partner_ids[i].size()) {
      throw std::invalid_argument(
          "Every bond needs a bond id and a list of partners");
    }
    for (std::size_t j = 0u; j < bond_ids[i].size(); ++j) {
      std::vector<int> particle_ids = {pids[i]};
      std::ranges::copy(partner_ids[i][j], std::back_inserter(particle_ids));
      check_bond_shape(system, bond_ids[i][j], particle_ids);
      std::ranges::copy(partner_ids[i][j], std::back_inserter(all_ids));
      new_bonds.emplace_back(bond_ids[i][j], std::move(particle_ids));
    }
  }
  // the old bonds of the particles are replaced, so only the new bonds can
  // collide with each other
  std::vector<BondView> views;
  views.reserve(new_bonds.size());
  for (auto const &[bond_id, particle_ids] : new_bonds) {
    views.emplace_back(bond_id, particle_ids);
  }
  check_no_bond_twice(views);
  check_particles_exist(system, all_ids);
  remove_owned_bonds(system, pids);
  for (auto const &[bond_id, particle_ids] : new_bonds) {
    add_bond(system, bond_id, particle_ids);
  }
}

void check_particles_exist(System::System const &system,
                           std::span<const int> particle_ids) {
  // a particle exists if it resides on one of the ranks
  std::vector<int> found_local;
  found_local.reserve(particle_ids.size());
  for (auto const pid : particle_ids) {
    found_local.push_back((non_ghost_particle(system, pid) != nullptr) ? 1 : 0);
  }
  auto found = found_local;
  if (not particle_ids.empty()) {
    boost::mpi::all_reduce(::comm_cart, found_local.data(),
                           static_cast<int>(found_local.size()), found.data(),
                           boost::mpi::maximum<int>());
  }
  for (std::size_t i = 0u; i < particle_ids.size(); ++i) {
    if (found[i] == 0) {
      throw std::runtime_error("Particle with id " +
                               std::to_string(particle_ids[i]) +
                               " does not exist");
    }
  }
}

void check_bond_shape(System::System const &system, int bond_id,
                      std::span<const int> particle_ids) {
  check_not_empty(particle_ids);
  if (not system.bonded_ias->contains(bond_id)) {
    throw std::invalid_argument("The bond type " + std::to_string(bond_id) +
                                " does not exist");
  }
  auto const owner_id = particle_ids[0];
  auto const partner_ids = particle_ids.subspan(1u);
  if (std::ranges::find(partner_ids, owner_id) != partner_ids.end()) {
    throw std::invalid_argument("Bond partners " + format_ids(partner_ids) +
                                " include the particle " +
                                std::to_string(owner_id) + " itself");
  }
  std::vector<int> sorted(partner_ids.begin(), partner_ids.end());
  std::ranges::sort(sorted);
  if (std::ranges::adjacent_find(sorted) != sorted.end()) {
    throw std::invalid_argument("Cannot add duplicate bond partners " +
                                format_ids(partner_ids) + " to particle " +
                                std::to_string(owner_id));
  }
  auto const n_partners = number_of_partners(*system.bonded_ias->at(bond_id));
  if (std::cmp_not_equal(partner_ids.size(), n_partners)) {
    throw std::invalid_argument("Bond " + std::to_string(bond_id) + " needs " +
                                std::to_string(n_partners) + " partners, got " +
                                std::to_string(partner_ids.size()));
  }
}

namespace {
std::string already_exists_message(int bond_id,
                                   std::span<const int> particle_ids) {
  return "Bond " + std::to_string(bond_id) + " with partners " +
         format_ids(particle_ids.subspan(1u)) + " already exists on particle " +
         std::to_string(particle_ids[0]);
}
} // namespace

void check_bond_can_be_added(System::System const &system, int bond_id,
                             std::span<const int> particle_ids) {
  check_bond_shape(system, bond_id, particle_ids);
  check_particles_exist(system, particle_ids);
  if (owns_bond(system, bond_id, particle_ids)) {
    throw std::runtime_error(already_exists_message(bond_id, particle_ids));
  }
}

namespace {
/**
 * @brief Checks of a batch of bonds that need communication, with a fixed
 * number of collectives: all particles exist, no bond appears twice in the
 * batch, and no bond exists already.
 */
void check_batch_can_be_added(System::System const &system,
                              std::span<BondView const> bonds) {
  // one collective for the existence of all particles, each checked once
  std::vector<int> participant_ids;
  for (auto const &bond : bonds) {
    std::ranges::copy(bond.particle_ids(), std::back_inserter(participant_ids));
  }
  std::ranges::sort(participant_ids);
  auto const duplicates = std::ranges::unique(participant_ids);
  participant_ids.erase(duplicates.begin(), duplicates.end());
  check_particles_exist(system, participant_ids);
  check_no_bond_twice(bonds);
  // one collective for the bonds that already exist: their owners know
  auto const exists_here = [&system](BondView const &bond) {
    return non_ghost_particle(system, bond.owner_id()) != nullptr and
           system.cell_structure->bond_table().contains(bond.bond_id(),
                                                        bond.particle_ids());
  };
  // index of the first bond that exists, or bonds.size() if none does
  auto const first_existing_here = static_cast<std::size_t>(
      std::ranges::find_if(bonds, exists_here) - bonds.begin());
  auto const first_existing = boost::mpi::all_reduce(
      ::comm_cart, first_existing_here, boost::mpi::minimum<std::size_t>());
  if (first_existing != bonds.size()) {
    auto const &bond = bonds[first_existing];
    throw std::runtime_error(
        already_exists_message(bond.bond_id(), bond.particle_ids()));
  }
}
} // namespace

void check_bonds_can_be_added(System::System const &system, int bond_id,
                              std::span<const int> particle_ids,
                              std::size_t n_particles) {
  if (n_particles == 0u or particle_ids.size() % n_particles != 0u) {
    throw std::invalid_argument(
        "Every bond needs the same number of particles");
  }
  std::vector<BondView> bonds;
  for (std::size_t i = 0u; i < particle_ids.size(); i += n_particles) {
    bonds.emplace_back(bond_id, particle_ids.subspan(i, n_particles));
    check_bond_shape(system, bond_id, bonds.back().particle_ids());
  }
  check_batch_can_be_added(system, bonds);
}

void add_encoded_bonds(System::System &system, std::span<const int> encoded) {
  // decode and validate all bonds before adding any
  std::vector<BondView> bonds;
  while (not encoded.empty()) {
    auto const [bond, rest] = BondEncoding::read(encoded);
    check_bond_shape(system, bond.bond_id(), bond.particle_ids());
    bonds.push_back(bond);
    encoded = rest;
  }
  check_batch_can_be_added(system, bonds);
  for (auto const &bond : bonds) {
    add_bond(system, bond.bond_id(), bond.particle_ids());
  }
}

void add_bonds(System::System &system, int bond_id,
               std::span<const int> particle_ids, std::size_t n_particles) {
  assert(n_particles != 0u and particle_ids.size() % n_particles == 0u);
  for (std::size_t i = 0u; i < particle_ids.size(); i += n_particles) {
    add_bond(system, bond_id, particle_ids.subspan(i, n_particles));
  }
}

void check_bond_can_be_removed(System::System const &system, int bond_id,
                               std::span<const int> particle_ids) {
  check_not_empty(particle_ids);
  if (not owns_bond(system, bond_id, particle_ids)) {
    throw std::runtime_error(
        "Bond " + std::to_string(bond_id) + " with partners " +
        format_ids(particle_ids.subspan(1u)) + " doesn't exist on particle " +
        std::to_string(particle_ids[0]));
  }
}

void check_bonded_interaction_unused(System::System const &system,
                                     std::optional<int> bond_id) {
  auto const rows = system.cell_structure->bond_table().rows();
  auto const used_here = std::ranges::any_of(rows, [&](BondRow const &row) {
    return not row.is_free() and (not bond_id or row.bond_id == *bond_id);
  });
  auto const used =
      boost::mpi::all_reduce(::comm_cart, used_here, std::logical_or<>());
  if (used) {
    throw std::runtime_error(
        bond_id
            ? "Cannot delete bonded interaction " + std::to_string(*bond_id) +
                  ": bonds between particles use it, remove them first"
            : std::string("Cannot delete the bonded interactions: bonds "
                          "between particles use them, remove them "
                          "first"));
  }
}

std::vector<int> gather_owned_bonds(System::System const &system,
                                    std::span<const int> pids,
                                    boost::mpi::communicator const &comm) {
  auto const &bond_table = system.cell_structure->bond_table();
  std::vector<int> local_encoded;
  for (auto const pid : pids) {
    if (non_ghost_particle(system, pid) == nullptr) {
      continue;
    }
    local_encoded.push_back(pid);
    auto const n_bonds_pos = local_encoded.size();
    local_encoded.push_back(0);
    for (auto const bond : bond_table.owned(pid)) {
      BondEncoding::append(local_encoded, bond);
      ++local_encoded[n_bonds_pos];
    }
  }
  // gather_buffer() works in place: the buffer holds the local part before
  // the call, and the parts of all ranks on the head node after it
  auto gathered = std::move(local_encoded);
  Utils::Mpi::gather_buffer(gathered, comm);
  return gathered;
}

std::unordered_map<int, std::vector<BondView>>
decode_owned_bonds(std::span<const int> gathered) {
  std::unordered_map<int, std::vector<BondView>> bonds_of;
  for (auto rest = gathered; not rest.empty();) {
    if (rest.size() < 2u or rest[1] < 0) {
      throw std::invalid_argument("Malformed bond data");
    }
    auto const pid = rest[0];
    auto const n_bonds = rest[1];
    rest = rest.subspan(2u);
    auto &bonds = bonds_of[pid];
    bonds.clear(); // a particle given twice is encoded twice
    for (int i = 0; i < n_bonds; ++i) {
      auto const [bond, next] = BondEncoding::read(rest);
      bonds.push_back(bond);
      rest = next;
    }
  }
  return bonds_of;
}

std::vector<BondValue> sync_bond_values(std::vector<BondValue> local_bonds,
                                        boost::mpi::communicator const &comm) {
  return Utils::Mpi::all_gathered(std::move(local_bonds), comm);
}

namespace {
/** @brief Owned bonds of particles, fetched to the head node. */
std::unordered_map<int, std::vector<BondValue>> bond_fetch_cache;
/** @brief Number of particles above which the cache is cleared. */
constexpr std::size_t bond_fetch_cache_max_size = std::size_t{1} << 20;
} // namespace

static void mpi_gather_owned_bonds_local(std::vector<int> const &pids) {
  auto const gathered =
      gather_owned_bonds(System::get_system(), pids, ::comm_cart);
  if (::comm_cart.rank() == 0) {
    if (bond_fetch_cache.size() + pids.size() > bond_fetch_cache_max_size) {
      bond_fetch_cache.clear();
    }
    for (auto const pid : pids) {
      bond_fetch_cache[pid].clear();
    }
    for (auto const &[pid, bonds] : decode_owned_bonds(gathered)) {
      auto &cached = bond_fetch_cache[pid];
      for (auto const &bond : bonds) {
        cached.push_back(BondValue::from(bond));
      }
    }
  }
}

REGISTER_CALLBACK(mpi_gather_owned_bonds_local)

void prefetch_owned_bonds(std::vector<int> const &pids) {
  std::vector<int> missing;
  for (auto const pid : pids) {
    if (not bond_fetch_cache.contains(pid)) {
      missing.push_back(pid);
    }
  }
  if (not missing.empty()) {
    Communication::mpiCallbacks().call_all(mpi_gather_owned_bonds_local,
                                           missing);
  }
}

std::vector<BondValue> const &get_owned_bonds(int pid) {
  prefetch_owned_bonds({pid});
  return bond_fetch_cache.at(pid);
}

void invalidate_bond_fetch_cache() { bond_fetch_cache.clear(); }

bool is_bond_storage_consistent(System::System const &system) {
  // every bond, once per local particle that lists it
  std::vector<std::pair<BondValue, int>> listings;
  for (auto const &p : system.cell_structure->local_particles()) {
    for (auto const bond :
         system.cell_structure->bond_table().bonds_of(p.id())) {
      listings.emplace_back(BondValue::from(bond), p.id());
    }
  }
  Utils::Mpi::gather_buffer(listings, ::comm_cart);
  auto consistent = true;
  if (::comm_cart.rank() == 0) {
    // for every bond, the number of times each particle lists it
    std::map<BondValue, std::map<int, int>> holders;
    for (auto const &[bond, holder] : listings) {
      ++holders[bond][holder];
    }
    for (auto const &[bond, counts] : holders) {
      auto const &ids = bond.particle_ids;
      // each distinct participant lists it once per stored copy
      std::map<int, int> expected;
      for (auto const pid : ids) {
        expected[pid] = counts.begin()->second;
      }
      if (counts != expected) {
        consistent = false;
        break;
      }
    }
  }
  boost::mpi::broadcast(::comm_cart, consistent, 0);
  return consistent;
}
