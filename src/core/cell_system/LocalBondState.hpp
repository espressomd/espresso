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
  using IdsType = Kokkos::View<int *, Kokkos::LayoutRight, execution_space>;
  using IdToIndex = Kokkos::View<int *, execution_space>;

  /** @brief Number of bonds, i.e. of rows that are filled. */
  int count = 0;
  /** @brief Per bond, its particles. */
  ListType list;
  /** @brief Per bond, the key of the bonded interaction. */
  IdsType ids;

  /**
   * @name Host-side element access
   * Same as <tt>list(row, col)</tt> and <tt>ids(row)</tt>, with the bounds
   * checked by an assertion instead of the Kokkos bounds check, whose
   * message formatting makes the static analyzer (clang-analyzer
   * ArrayBound) report a false positive when it is reached from a loop.
   * Use them in host code that fills or reorders the list.
   */
  /**@{*/
  int &particle(std::size_t row, std::size_t col) const {
    assert(row < list.extent(0) and col < N);
    return list.data()[row * N + col];
  }
  int &bond_id(std::size_t row) const {
    assert(row < ids.extent(0));
    return ids.data()[row];
  }
  /**@}*/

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
  int n_new_bonds() const { return static_cast<int>(m_new_ids.size()); }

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
  std::vector<int> m_new_list, m_new_ids;
#endif // ESPRESSO_COLLISION_DETECTION
};

/**
 * @brief Flat lists of the bonds evaluated on this MPI rank, by number of
 * particles.
 */
struct LocalBondState {
  using execution_space = LocalBondList<2>::execution_space;
  using IdToIndex = LocalBondList<2>::IdToIndex;
  using CountsType =
      Kokkos::View<int *[3], Kokkos::LayoutRight, execution_space>;

  LocalBondList<2> pairs;
  LocalBondList<3> angles;
  LocalBondList<4> dihedrals;

  /**
   * @brief Scratch space to fill the lists in parallel: per particle, the
   * number and then the first entry of the bonds it owns in each list.
   */
  CountsType counts;
  /** @brief Scratch space: per particle, the next free entry in each list. */
  CountsType cursors;

  /**
   * @name Host-side access to the scratch space
   * Same as <tt>counts(i, kind)</tt> and <tt>cursors(i, kind)</tt>, without
   * the Kokkos bounds check (see @ref LocalBondList::particle).
   */
  /**@{*/
  int &count(std::size_t i, std::size_t kind) const {
    assert(i < counts.extent(0) and kind < 3u);
    return counts.data()[3u * i + kind];
  }
  int &cursor(std::size_t i, std::size_t kind) const {
    assert(i < cursors.extent(0) and kind < 3u);
    return cursors.data()[3u * i + kind];
  }
  /**@}*/
  /**
   * @brief Scratch space: per row of the bond table, the index of the owner
   * and the list of the bond (number of particles minus 2), or
   * @ref not_evaluated if the bond is not evaluated on this rank.
   */
  std::vector<int> row_owner;
  std::vector<std::uint8_t> row_kind;
  static constexpr std::uint8_t not_evaluated = 255u;
  /** @brief Scratch space: per list entry, the row of the bond table. */
  std::array<std::vector<std::uint32_t>, 3> entry_row;

  bool empty() const {
    return pairs.count == 0 and angles.count == 0 and dihedrals.count == 0;
  }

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
};
