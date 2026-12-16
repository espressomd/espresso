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

#include "BondTable.hpp"
#include "bond_error.hpp"

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// LocalBondState.hpp stores row indices without knowing BondTable
static_assert(std::is_same_v<BondTable::RowIndex, std::uint32_t>);

template <std::size_t N>
void LocalBondList<N>::reserve(std::size_t n_rows, bool keep) {
  auto const alloc = Kokkos::view_alloc(Kokkos::WithoutInitializing);
  if (not list.is_allocated()) {
    list =
        ListType(Kokkos::view_alloc(execution_space{},
                                    Kokkos::WithoutInitializing, "bond_list"),
                 n_rows);
    bond_ids =
        BondIdsType(Kokkos::view_alloc(execution_space{},
                                       Kokkos::WithoutInitializing, "bond_ids"),
                    n_rows);
  } else if (list.extent(0) < n_rows) {
    if (keep) {
      auto const capacity = std::max(n_rows, 2u * list.extent(0));
      Kokkos::resize(alloc, list, capacity);
      Kokkos::resize(alloc, bond_ids, capacity);
    } else {
      Kokkos::realloc(alloc, list, n_rows);
      Kokkos::realloc(alloc, bond_ids, n_rows);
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
  bond_ids = BondIdsType();
}

template <std::size_t N> void LocalBondList<N>::reset() {
  count = 0;
#ifdef ESPRESSO_COLLISION_DETECTION
  m_new_list.clear();
  m_new_bond_ids.clear();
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
  m_new_bond_ids.emplace_back(bond_id);
}

template <std::size_t N> void LocalBondList<N>::discard_new_bonds() {
  m_new_list.clear();
  m_new_bond_ids.clear();
}

template <std::size_t N> void LocalBondList<N>::merge_new_bonds() {
  if (m_new_bond_ids.empty()) {
    return;
  }
  auto const n_new = m_new_bond_ids.size();
  auto const old_count = static_cast<std::size_t>(count);
  reserve(old_count + n_new, true);
  for (std::size_t i = 0u; i < n_new; ++i) {
    for (std::size_t col = 0u; col < N; ++col) {
      list(old_count + i, col) = m_new_list[i * N + col];
    }
    bond_ids(old_count + i) = m_new_bond_ids[i];
  }
  count += static_cast<int>(n_new);
  m_new_list.clear();
  m_new_bond_ids.clear();
}
#endif // ESPRESSO_COLLISION_DETECTION

template struct LocalBondList<2>;
template struct LocalBondList<3>;
template struct LocalBondList<4>;

void LocalBondState::clear() {
  pairs.clear();
  angles.clear();
  dihedrals.clear();
  m_offsets = PerParticleType();
  m_write_pos = PerParticleType();
  m_row_owner = {};
  m_row_kind = {};
  m_entry_row_idx = {};
}

void LocalBondState::reset() {
  pairs.reset();
  angles.reset();
  dihedrals.reset();
}

namespace {
using Policy = Kokkos::RangePolicy<LocalBondState::execution_space>;

/**
 * @brief Element <tt>(i, j)</tt> of a host View with @c LayoutRight, the
 * bounds checked by an assertion. Same as <tt>view(i, j)</tt>, without the
 * Kokkos bounds check, whose message formatting makes the static analyzer
 * (clang-analyzer ArrayBound) report a false positive when it is reached
 * from a loop. For a rank-1 View, @c extent(1) is 1 and @p j must be 0.
 */
template <class View>
auto &at(View const &view, std::size_t i, std::size_t j = 0u) {
  assert(i < view.extent(0) and j < view.extent(1));
  return view.data()[i * view.extent(1) + j];
}

/** @brief Index of the list of a bond with @p n_particles particles. */
constexpr std::size_t list_of(std::size_t n_particles) {
  return n_particles - 2u;
}

/** @brief Whether a bond is evaluated on this rank, i.e. is stored and its
 *  owner (its first particle) resides here. */
bool is_owned_here(BondRow const &row) {
  return not row.is_free() and row.n >= 2u and (row.local_mask & 1u) != 0u;
}

/**
 * @brief Whether a bond can be evaluated: it has partners, which all are
 * local or ghost particles, i.e. have an index.
 *
 * Reading the raw data keeps the message formatting of the Kokkos bounds
 * check out of the paths of the static analyzer, which reports a false
 * positive there (see @ref at()).
 */
bool has_partners_here(BondView const &bond,
                       LocalBondState::IdToIndex const &id_to_index) {
  auto const *const index_of = id_to_index.data();
  auto const n_ids = id_to_index.extent(0);
  auto const partner_ids = bond.partner_ids();
  return not partner_ids.empty() and
         std::ranges::all_of(partner_ids, [index_of, n_ids](int pid) {
           return pid >= 0 and static_cast<std::size_t>(pid) < n_ids and
                  index_of[pid] != -1;
         });
}

/**
 * @brief Sort the entries <tt>[begin, end)</tt> of a bond list by the index
 * of the row of the bond table they were taken from, so that the order of the
 * bonds of a particle doesn't depend on the order in which threads stored them.
 * Particles own few bonds, so an insertion sort is used.
 */
template <std::size_t N>
void sort_by_row_index(LocalBondList<N> &bonds,
                       std::vector<BondTable::RowIndex> &row_indices, int begin,
                       int end) {
  assert(0 <= begin and begin <= end);
  auto const first = static_cast<std::size_t>(begin);
  auto const last = static_cast<std::size_t>(end);
  for (auto i = first + 1u; i < last; ++i) {
    for (auto j = i; j > first and row_indices[j - 1u] > row_indices[j]; --j) {
      std::swap(row_indices[j - 1u], row_indices[j]);
      std::swap(at(bonds.bond_ids, j - 1u), at(bonds.bond_ids, j));
      for (std::size_t col = 0u; col < N; ++col) {
        std::swap(at(bonds.list, j - 1u, col), at(bonds.list, j, col));
      }
    }
  }
}
} // namespace

void LocalBondState::build(BondTable const &bond_table,
                           IdToIndex const &id_to_index, std::size_t n_part) {
  // Every bond enters the lists once, on the rank of its owner. The bonds
  // are sorted by the index of their owner, so that the bond loops access
  // the particle data in memory order, and the bonds of a particle by their
  // row index in the bond table, so that the order doesn't depend on the
  // number of threads. The rows of the bond table are scanned linearly: every
  // bond is classified and counted per owner, the counts are turned into
  // offsets, the bonds are stored at the offsets of their owner, and the
  // few bonds of every particle are put in order.
  if (bond_table.empty()) {
    // nothing to scan, e.g. in systems without bonds
    resize_lists({});
    return;
  }
  prepare_scratch(bond_table.rows().size(), n_part);
  auto const n_unresolved = classify_rows(bond_table, id_to_index, n_part);
  resize_lists(compute_offsets(n_part));
  fill_entries(bond_table, id_to_index);
  sort_entries(n_part);
  Kokkos::fence();
  if (n_unresolved != 0) {
    report_unresolved(bond_table, id_to_index);
  }
}

void LocalBondState::resize_lists(std::array<int, n_lists> const &n_entries) {
  pairs.resize(n_entries[0]);
  angles.resize(n_entries[1]);
  dihedrals.resize(n_entries[2]);
  for (std::size_t k = 0u; k < n_lists; ++k) {
    m_entry_row_idx[k].resize(static_cast<std::size_t>(n_entries[k]));
  }
}

void LocalBondState::prepare_scratch(std::size_t n_rows, std::size_t n_part) {
  for (auto const &[view, label] :
       {std::pair{&m_offsets, "bond_offsets"},
        std::pair{&m_write_pos, "bond_write_pos"}}) {
    if (view->extent(0) < n_part) {
      *view = PerParticleType(Kokkos::view_alloc(execution_space{},
                                                 Kokkos::WithoutInitializing,
                                                 std::string{label}),
                              n_part);
    }
  }
  auto const particle_range = std::make_pair(std::size_t{0}, n_part);
  Kokkos::deep_copy(execution_space{},
                    Kokkos::subview(m_write_pos, particle_range, Kokkos::ALL),
                    0);
  m_row_owner.resize(n_rows);
  m_row_kind.resize(n_rows);
}

/** @return number of bonds owned here whose partners are not known. */
int LocalBondState::classify_rows(BondTable const &bond_table,
                                  IdToIndex const &id_to_index,
                                  std::size_t n_part) {
  auto const table_rows = bond_table.rows();
  auto const *const index_of = id_to_index.data();
  // m_write_pos holds the counts until compute_offsets()
  auto const &counts = m_write_pos;
  auto &row_owner = m_row_owner;
  auto &row_kind = m_row_kind;
  int n_unresolved = 0;
  Kokkos::parallel_reduce(
      "classify_local_bonds", Policy(std::size_t{0}, table_rows.size()),
      [&](std::size_t const row_idx, int &unresolved) {
        auto const &row = table_rows[row_idx];
        row_kind[row_idx] = not_evaluated;
        if (not is_owned_here(row)) {
          return;
        }
        if (not has_partners_here(row.view(), id_to_index)) {
          ++unresolved;
          return;
        }
        auto const owner = index_of[row.ids[0]];
        assert(owner >= 0 and static_cast<std::size_t>(owner) < n_part);
        auto const kind = list_of(row.n);
        row_owner[row_idx] = owner;
        row_kind[row_idx] = static_cast<std::uint8_t>(kind);
        Kokkos::atomic_inc(&at(counts, static_cast<std::size_t>(owner), kind));
      },
      n_unresolved);
  return n_unresolved;
}

/** @brief Turn the counts in @ref m_write_pos into offsets, stored in
 *  @ref m_offsets and as the start of @ref m_write_pos.
 *  @return number of entries of each list. */
std::array<int, LocalBondState::n_lists>
LocalBondState::compute_offsets(std::size_t n_part) {
  auto const &offsets = m_offsets;
  auto const &write_pos = m_write_pos;
  std::array<int, n_lists> n_entries{};
  for (std::size_t k = 0u; k < n_lists; ++k) {
    Kokkos::parallel_scan(
        "offset_local_bonds", Policy(std::size_t{0}, n_part),
        [&offsets, &write_pos, k](std::size_t const i, int &offset,
                                  bool const is_final) {
          auto const n_bonds = at(write_pos, i, k);
          if (is_final) {
            at(offsets, i, k) = offset;
            at(write_pos, i, k) = offset;
          }
          offset += n_bonds;
        },
        n_entries[k]);
  }
  return n_entries;
}

/** @brief Store the bonds at the offsets of their owner. */
void LocalBondState::fill_entries(BondTable const &bond_table,
                                  IdToIndex const &id_to_index) {
  auto const table_rows = bond_table.rows();
  auto const *const index_of = id_to_index.data();
  auto const &write_pos = m_write_pos;
  auto const &row_owner = m_row_owner;
  auto const &row_kind = m_row_kind;
  auto &entry_row_idx = m_entry_row_idx;
  auto const fill = [&](auto &bonds, BondRow const &row, std::size_t index) {
    for (std::size_t col = 0u; col < row.n; ++col) {
      at(bonds.list, index, col) = index_of[row.ids[col]];
    }
    at(bonds.bond_ids, index) = row.bond_id;
  };
  Kokkos::parallel_for(
      "fill_local_bonds", Policy(std::size_t{0}, table_rows.size()),
      [&](std::size_t const row_idx) {
        if (row_kind[row_idx] == not_evaluated) {
          return;
        }
        auto const kind = static_cast<std::size_t>(row_kind[row_idx]);
        auto const owner = static_cast<std::size_t>(row_owner[row_idx]);
        auto const &row = table_rows[row_idx];
        auto const index = static_cast<std::size_t>(
            Kokkos::atomic_fetch_add(&at(write_pos, owner, kind), 1));
        entry_row_idx[kind][index] = static_cast<BondTable::RowIndex>(row_idx);
        switch (kind) {
        case 0u:
          fill(pairs, row, index);
          break;
        case 1u:
          fill(angles, row, index);
          break;
        case 2u:
          fill(dihedrals, row, index);
          break;
        default:
          assert(false);
        }
      });
}

/** @brief Put the bonds of every owner in the order of their row index.
 *  The bonds of particle @c i in list @c k are the entries from
 *  <tt>m_offsets(i, k)</tt> to <tt>m_write_pos(i, k)</tt>, excluded. */
void LocalBondState::sort_entries(std::size_t n_part) {
  auto const &offsets = m_offsets;
  auto const &write_pos = m_write_pos;
  auto &entry_row_idx = m_entry_row_idx;
  Kokkos::parallel_for(
      "sort_local_bonds", Policy(std::size_t{0}, n_part),
      [&](std::size_t const i) {
        sort_by_row_index(pairs, entry_row_idx[0], at(offsets, i, 0),
                          at(write_pos, i, 0));
        sort_by_row_index(angles, entry_row_idx[1], at(offsets, i, 1),
                          at(write_pos, i, 1));
        sort_by_row_index(dihedrals, entry_row_idx[2], at(offsets, i, 2),
                          at(write_pos, i, 2));
      });
}

void LocalBondState::report_unresolved(BondTable const &bond_table,
                                       IdToIndex const &id_to_index) {
  for (auto const &row : bond_table.rows()) {
    if (is_owned_here(row) and not has_partners_here(row.view(), id_to_index)) {
      bond_resolution_error(row.view().partner_ids());
    }
  }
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
