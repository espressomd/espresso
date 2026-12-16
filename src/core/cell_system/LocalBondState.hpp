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

#pragma once

#include <config/config.hpp>

#include <Kokkos_Core.hpp>

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

/**
 * @brief Flat list of the bonds between @p N particles that are evaluated
 * on this MPI rank.
 *
 * Each row holds the particles of one bond, the owner first, as indices
 * into the particle arrays. The views can hold more rows than
 * @ref count, so that their memory is reused when the list is refilled.
 */
template <std::size_t N> struct LocalBondList {
  using execution_space = Kokkos::DefaultHostExecutionSpace;
  using ListType = Kokkos::View<int *[N], Kokkos::LayoutRight, execution_space>;
  using BondIdsType = Kokkos::View<int *, Kokkos::LayoutRight, execution_space>;
  using IdToIndex = Kokkos::View<int *, execution_space>;

  /** @brief Number of bonds, i.e. of rows that are filled. */
  int count = 0;
  /** @brief Per bond, its particles. */
  ListType list;
  /** @brief Per bond, the key of the bonded interaction (not particle
   *  ids, unlike @ref BondRow::ids). */
  BondIdsType bond_ids;

  /**
   * @brief Make the list hold @p n_rows bonds, which the caller fills in.
   * The memory is kept if it suffices; registered new bonds are dropped.
   */
  void resize(int n_rows);

  /** @brief Empty the list and release its memory. */
  void clear();

  /** @brief Empty the list, keeping its memory. */
  void reset();

#ifdef ESPRESSO_COLLISION_DETECTION
  /**
   * @brief Register a bond created after the list was filled.
   * It is neither stored nor counted before @ref merge_new_bonds(), so that
   * the bond loops never see a row that is not filled.
   */
  void add_new_bond(int bond_id, std::span<const int> particle_ids,
                    IdToIndex const &id_to_index);

  /** @brief Number of bonds registered but not merged yet. */
  int n_new_bonds() const { return static_cast<int>(m_new_bond_ids.size()); }

  /** @brief Forget the bonds that were registered but not merged. */
  void discard_new_bonds();

  /** @brief Store the registered bonds at the end of the list. */
  void merge_new_bonds();
#endif // ESPRESSO_COLLISION_DETECTION

private:
  /**
   * @brief Make room for @p n_rows bonds.
   * @param n_rows  Required number of rows.
   * @param keep    Whether the filled rows have to be kept. The memory then
   *                grows geometrically, since bonds are appended in small
   *                batches.
   */
  void reserve(std::size_t n_rows, bool keep);

#ifdef ESPRESSO_COLLISION_DETECTION
  /** @brief Particle indices and bond ids of the registered bonds. */
  std::vector<int> m_new_list, m_new_bond_ids;
#endif // ESPRESSO_COLLISION_DETECTION
};

class BondTable;

/**
 * @brief Flat lists of the bonds evaluated on this MPI rank, by number of
 * particles.
 */
struct LocalBondState {
  using execution_space = LocalBondList<2>::execution_space;
  using IdToIndex = LocalBondList<2>::IdToIndex;

  LocalBondList<2> pairs;
  LocalBondList<3> angles;
  LocalBondList<4> dihedrals;

  bool empty() const {
    return pairs.count == 0 and angles.count == 0 and dihedrals.count == 0;
  }

  /**
   * @brief Fill the lists from the bonds owned by the particles of this
   * rank, as indices into the unique particles, ordered by the index of the
   * owner and then by row index in the bond table. Bonds whose partners
   * are not known on this rank are reported (bond_resolution_error()) and
   * not stored.
   *
   * @param bond_table   Bonds of this rank.
   * @param id_to_index  Index of every local and ghost particle, or -1.
   * @param n_part       Number of unique particles.
   */
  void build(BondTable const &bond_table, IdToIndex const &id_to_index,
             std::size_t n_part);

  /** @brief Empty the lists and release their memory. */
  void clear();

  /** @brief Empty the lists, keeping their memory. */
  void reset();

#ifdef ESPRESSO_COLLISION_DETECTION
  /** @copydoc LocalBondList::add_new_bond */
  void add_new_bond(int bond_id, std::span<const int> particle_ids,
                    IdToIndex const &id_to_index);
  /** @copydoc LocalBondList::discard_new_bonds */
  void discard_new_bonds();
  /** @copydoc LocalBondList::merge_new_bonds */
  void merge_new_bonds();
#endif // ESPRESSO_COLLISION_DETECTION

private:
  /** @brief Number of lists: pairs, angles, dihedrals. */
  static constexpr std::size_t n_lists = 3u;
  /** @brief Marks a row of the bond table not evaluated on this rank. */
  static constexpr std::uint8_t not_evaluated = 255u;

  /** @brief One value per particle and list. */
  using PerParticleType =
      Kokkos::View<int *[n_lists], Kokkos::LayoutRight, execution_space>;

  /** @name Scratch space of @ref build(), kept to reuse its memory. */
  /**@{*/
  /** @brief Per particle, the first entry of the bonds it owns in each
   *  list. Set by @ref compute_offsets() and not changed afterwards. */
  PerParticleType m_offsets;
  /** @brief Per particle and list: the number of bonds it owns, counted by
   *  @ref classify_rows(); then the next entry to write, which starts at
   *  the offset and is advanced by @ref fill_entries(); once all bonds are
   *  stored, the end of the bonds of the particle. */
  PerParticleType m_write_pos;
  /** @brief Per row index of the bond table, the index of the owner. */
  std::vector<int> m_row_owner;
  /** @brief Per row index of the bond table, the list of the bond, or
   *  @c not_evaluated. */
  std::vector<std::uint8_t> m_row_kind;
  /** @brief Per list entry, the index of its row in the bond table. */
  std::array<std::vector<std::uint32_t>, n_lists> m_entry_row_idx;
  /**@}*/

  void resize_lists(std::array<int, n_lists> const &n_entries);
  void prepare_scratch(std::size_t n_rows, std::size_t n_part);
  int classify_rows(BondTable const &bond_table, IdToIndex const &id_to_index,
                    std::size_t n_part);
  std::array<int, n_lists> compute_offsets(std::size_t n_part);
  void fill_entries(BondTable const &bond_table, IdToIndex const &id_to_index);
  void sort_entries(std::size_t n_part);
  static void report_unresolved(BondTable const &bond_table,
                                IdToIndex const &id_to_index);
};
