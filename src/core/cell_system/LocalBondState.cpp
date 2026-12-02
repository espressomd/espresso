/*
 * Copyright (C) 2026 The ESPResSo project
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

#include <config/config.hpp>

#include "LocalBondState.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>
#include <vector>

template <std::size_t N>
void LocalBondList<N>::reserve(std::size_t n_rows, bool keep) {
  auto const alloc = Kokkos::view_alloc(Kokkos::WithoutInitializing);
  if (not list.is_allocated()) {
    list =
        ListType(Kokkos::view_alloc(execution_space{},
                                    Kokkos::WithoutInitializing, "bond_list"),
                 n_rows);
    ids = IdsType(Kokkos::view_alloc(execution_space{},
                                     Kokkos::WithoutInitializing, "bond_ids"),
                  n_rows);
  } else if (list.extent(0) < n_rows) {
    if (keep) {
      auto const capacity = std::max(n_rows, 2u * list.extent(0));
      Kokkos::resize(alloc, list, capacity);
      Kokkos::resize(alloc, ids, capacity);
    } else {
      Kokkos::realloc(alloc, list, n_rows);
      Kokkos::realloc(alloc, ids, n_rows);
    }
  }
}

template <std::size_t N> void LocalBondList<N>::resize(int n_rows) {
  assert(n_rows >= 0);
  reset();
  reserve(static_cast<std::size_t>(n_rows), false);
  count = n_rows;
}

template <std::size_t N> void LocalBondList<N>::clear() {
  reset();
  // Reset Kokkos Views to default (unallocated) state
  list = ListType();
  ids = IdsType();
}

template <std::size_t N> void LocalBondList<N>::reset() {
  count = 0;
#ifdef ESPRESSO_COLLISION_DETECTION
  m_new_list.clear();
  m_new_ids.clear();
#endif
}

#ifdef ESPRESSO_COLLISION_DETECTION
template <std::size_t N>
void LocalBondList<N>::add_new_bond(int bond_id,
                                    std::span<const int> particle_ids,
                                    IdToIndex const &id_to_index) {
  assert(particle_ids.size() == N);
  for (auto const pid : particle_ids) {
    assert(pid >= 0 and static_cast<std::size_t>(pid) < id_to_index.extent(0));
    // The bounds are checked above. Reading the raw data keeps the
    // message formatting of the Kokkos bounds check out of the paths of
    // the static analyzer, which reports a false positive there.
    auto const index = id_to_index.data()[pid];
    assert(index != -1);
    m_new_list.emplace_back(index);
  }
  m_new_ids.emplace_back(bond_id);
}

template <std::size_t N> void LocalBondList<N>::discard_new_bonds() {
  m_new_list.clear();
  m_new_ids.clear();
}

template <std::size_t N> void LocalBondList<N>::merge_new_bonds() {
  if (m_new_ids.empty()) {
    return;
  }
  auto const n_new = m_new_ids.size();
  auto const old_count = static_cast<std::size_t>(count);
  reserve(old_count + n_new, true);
  for (std::size_t i = 0u; i < n_new; ++i) {
    for (std::size_t col = 0u; col < N; ++col) {
      particle(old_count + i, col) = m_new_list[i * N + col];
    }
    bond_id(old_count + i) = m_new_ids[i];
  }
  count += static_cast<int>(n_new);
  m_new_list.clear();
  m_new_ids.clear();
}
#endif // ESPRESSO_COLLISION_DETECTION

template struct LocalBondList<2>;
template struct LocalBondList<3>;
template struct LocalBondList<4>;

void LocalBondState::clear() {
  pairs.clear();
  angles.clear();
  dihedrals.clear();
  counts = CountsType();
  cursors = CountsType();
  row_owner = {};
  row_kind = {};
  entry_row = {};
}

void LocalBondState::reset() {
  pairs.reset();
  angles.reset();
  dihedrals.reset();
}

#ifdef ESPRESSO_COLLISION_DETECTION
void LocalBondState::add_new_bond(int bond_id,
                                  std::span<const int> particle_ids,
                                  IdToIndex const &id_to_index) {
  switch (particle_ids.size()) {
  case 2u:
    pairs.add_new_bond(bond_id, particle_ids, id_to_index);
    break;
  case 3u:
    angles.add_new_bond(bond_id, particle_ids, id_to_index);
    break;
  case 4u:
    dihedrals.add_new_bond(bond_id, particle_ids, id_to_index);
    break;
  default:
    break;
  }
}

void LocalBondState::discard_new_bonds() {
  pairs.discard_new_bonds();
  angles.discard_new_bonds();
  dihedrals.discard_new_bonds();
}

void LocalBondState::merge_new_bonds() {
  pairs.merge_new_bonds();
  angles.merge_new_bonds();
  dihedrals.merge_new_bonds();
}
#endif // ESPRESSO_COLLISION_DETECTION
