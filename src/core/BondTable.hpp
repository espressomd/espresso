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

#include <boost/unordered/unordered_flat_map.hpp>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

/** @brief Maximal number of particles in a bond. */
inline constexpr std::size_t max_bond_particles = 4u;

/**
 * @brief Read-only view on one bond.
 *
 * A bond is the key of a bonded interaction and the ids of the
 * participating particles in creation order. The first particle is the
 * owner of the bond: the bond is evaluated on the MPI rank where the owner
 * resides.
 *
 * The view doesn't own the particle ids: it must not outlive the
 * @ref BondRow or buffer it refers to. Use @ref BondValue to keep a bond.
 */
class BondView {
  int m_bond_id = -1;
  std::span<const int> m_ids;

public:
  BondView() = default;
  BondView(int bond_id, std::span<const int> particle_ids)
      : m_bond_id(bond_id), m_ids(particle_ids) {}

  /** @brief Key of the bonded interaction. */
  int bond_id() const { return m_bond_id; }
  /** @brief Participants in creation order; the first one is the owner. */
  std::span<const int> particle_ids() const { return m_ids; }
  int owner_id() const { return m_ids.front(); }
  std::span<const int> partner_ids() const { return m_ids.subspan(1u); }
  bool has_participant(int pid) const {
    return std::ranges::find(m_ids, pid) != m_ids.end();
  }
  /** @brief Same bond id and same participants in the same order. */
  bool matches(int bond_id, std::span<const int> particle_ids) const {
    return m_bond_id == bond_id and std::ranges::equal(m_ids, particle_ids);
  }
};

/**
 * @brief Storage of one bond in a @ref BondTable. It is a fixed-size slot, free
 * when @ref bond_id is negative, so that freed rows can be reused.
 */
struct BondRow {
  /** @brief Key of the bonded interaction, negative for a free row. */
  int bond_id = -1;
  /** @brief Number of participants. */
  std::uint16_t n = 0u;
  /** @brief Bit @c i is set if participant @c i resides on this rank. */
  std::uint16_t local_mask = 0u;
  /** @brief Participants in creation order, owner first. */
  std::array<int, max_bond_particles> ids{};

  bool is_free() const { return bond_id < 0; }
  std::span<const int> particle_ids() const { return {ids.data(), n}; }
  /** @brief The bond, as a view on this row. */
  BondView view() const { return {bond_id, particle_ids()}; }
  /** @brief Bits of the positions at which a particle participates. */
  std::uint16_t mask_of(int pid) const {
    std::uint16_t mask = 0u;
    for (std::size_t i = 0u; i < n; ++i) {
      if (ids[i] == pid) {
        mask = static_cast<std::uint16_t>(mask | (1u << i));
      }
    }
    return mask;
  }
  /** @brief Whether a participant resides on this rank. */
  bool is_local(int pid) const { return (local_mask & mask_of(pid)) != 0u; }
};

/**
 * @brief Flat encoding of bonds in a buffer of ints, e.g. to communicate
 * them or write them to a file: one bond after the other, each as
 * <tt>[bond_id, n, id_0, ..., id_{n-1}]</tt>.
 */
namespace BondEncoding {
/** @brief Append a bond to a buffer. */
inline void append(std::vector<int> &buffer, BondView const &bond) {
  auto const ids = bond.particle_ids();
  buffer.push_back(bond.bond_id());
  buffer.push_back(static_cast<int>(ids.size()));
  buffer.insert(buffer.end(), ids.begin(), ids.end());
}

/**
 * @brief Read the first bond of a buffer.
 * @return the bond, which refers to the buffer, and the rest of the buffer.
 * @throw std::invalid_argument if the buffer does not start with a valid
 *        bond.
 */
inline std::pair<BondView, std::span<const int>>
read(std::span<const int> buffer) {
  if (buffer.size() < 2u or buffer[0] < 0 or buffer[1] < 1 or
      static_cast<std::size_t>(buffer[1]) > max_bond_particles or
      buffer.size() < 2u + static_cast<std::size_t>(buffer[1])) {
    throw std::invalid_argument("Malformed bond data");
  }
  auto const n = static_cast<std::size_t>(buffer[1]);
  return {BondView{buffer[0], buffer.subspan(2u, n)}, buffer.subspan(2u + n)};
}
} // namespace BondEncoding

/**
 * @brief The bonds of the particles residing on this MPI rank.
 *
 * Every bond with at least one participant on this rank is stored once, as
 * a fixed-size row. A bond is therefore known on every rank where one of
 * its participants resides, and on no other rank. The bond information is
 * kept separate from the particles: when a particle moves to another rank,
 * the rows it participates in are shipped with it (@ref extract(),
 * @ref insert()).
 *
 * A bond is identified by its bond id and its participants in creation
 * order, and is stored at most once: e.g. (1, 2) and (2, 1) are different
 * bonds, but (1, 2) cannot be stored twice.
 *
 * A map from every local particle to the indices of the rows it
 * participates in serves the per-particle queries, e.g. the bonds a particle
 * owns, from which the flat bond lists of the force kernels are built. A
 * second map lists, for every participant residing on another rank, the
 * indices of the rows it appears in, so that all bonds of a particle can be
 * removed on every rank without communication (@ref remove_bonds_of()). Only
 * bonds across rank boundaries have entries in that second map.
 *
 * Naming: a @e row is a @ref BondRow, a @e row index (@ref RowIndex) is its
 * position in @ref rows().
 */
class BondTable {
public:
  /** @brief Position of a row in @ref rows(). */
  using RowIndex = std::uint32_t;

private:
  using RowIndexMap = boost::unordered_flat_map<int, std::vector<RowIndex>>;

  std::vector<BondRow> m_rows;
  /** @brief Indices of the free rows, reused by new bonds. */
  std::vector<RowIndex> m_free_row_indices;
  /** @brief For every local particle, the indices of the rows it
   *  participates in, in the order it became a local participant of them. */
  RowIndexMap m_local_id_to_row_indices;
  /** @brief For every particle residing on another rank, the indices of the
   *  rows it participates in. */
  RowIndexMap m_remote_id_to_row_indices;

  inline static std::vector<RowIndex> const no_row_indices{};

  /** @brief Indices of the rows a local particle participates in; empty for
   *  a particle residing on another rank or without bonds. */
  std::vector<RowIndex> const &row_indices_of(int pid) const {
    auto const it = m_local_id_to_row_indices.find(pid);
    return (it == m_local_id_to_row_indices.end()) ? no_row_indices
                                                   : it->second;
  }

  /** @brief Call @p f once for every distinct participant of a row. */
  template <typename F>
  void for_each_distinct(BondRow const &row, F &&f) const {
    for (std::size_t i = 0u; i < row.n; ++i) {
      if (std::find(row.ids.begin(), row.ids.begin() + i, row.ids[i]) ==
          row.ids.begin() + i) {
        f(row.ids[i]);
      }
    }
  }

  static void push(RowIndexMap &map, int pid, RowIndex row_idx) {
    map[pid].push_back(row_idx);
  }

  static void pop(RowIndexMap &map, int pid, RowIndex row_idx) {
    auto const it = map.find(pid);
    if (it == map.end()) {
      return;
    }
    auto &row_indices = it->second;
    // recently added rows are the most likely to be removed
    auto const pos =
        std::find(row_indices.rbegin(), row_indices.rend(), row_idx);
    if (pos == row_indices.rend()) {
      return;
    }
    row_indices.erase(std::next(pos).base());
    if (row_indices.empty()) {
      map.erase(it);
    }
  }

  /** @brief Find the index of the row of a bond among the rows of its
   *  participants. */
  std::optional<RowIndex> find_row_index(int bond_id,
                                         std::span<const int> ids) const {
    // every participant of a stored bond lists it in exactly one of the two
    // maps: search the participant with the fewest rows
    auto const &remote_row_indices_of = [this](int pid) -> auto const & {
      auto const it = m_remote_id_to_row_indices.find(pid);
      return (it == m_remote_id_to_row_indices.end()) ? no_row_indices
                                                      : it->second;
    };
    if (ids.empty()) {
      return std::nullopt;
    }
    auto best = ids[0];
    auto best_size = std::numeric_limits<std::size_t>::max();
    for (auto const pid : ids) {
      auto const size =
          row_indices_of(pid).size() + remote_row_indices_of(pid).size();
      if (size < best_size) {
        best = pid;
        best_size = size;
      }
    }
    for (auto const *row_indices :
         {&row_indices_of(best), &remote_row_indices_of(best)}) {
      for (auto const row_idx : *row_indices) {
        if (m_rows[row_idx].view().matches(bond_id, ids)) {
          return row_idx;
        }
      }
    }
    return std::nullopt;
  }

  /** @brief Create a row with no local participant yet and return its
   *  index. The caller must then call @c mark_local() for each participant
   *  residing on this rank. */
  RowIndex new_row(int bond_id, std::span<const int> ids) {
    assert(bond_id >= 0);
    assert(not ids.empty() and ids.size() <= max_bond_particles);
    RowIndex row_idx;
    if (m_free_row_indices.empty()) {
      row_idx = static_cast<RowIndex>(m_rows.size());
      m_rows.emplace_back();
    } else {
      row_idx = m_free_row_indices.back();
      m_free_row_indices.pop_back();
    }
    auto &row = m_rows[row_idx];
    row.bond_id = bond_id;
    row.n = static_cast<std::uint16_t>(ids.size());
    row.local_mask = 0u;
    row.ids = {};
    std::ranges::copy(ids, row.ids.begin());
    for_each_distinct(
        row, [&](int pid) { push(m_remote_id_to_row_indices, pid, row_idx); });
    return row_idx;
  }

  /** @brief Mark a participant of a row as residing on this rank. */
  void mark_local(int pid, RowIndex row_idx) {
    auto &row = m_rows[row_idx];
    auto const mask = row.mask_of(pid);
    if (mask == 0u or (row.local_mask & mask) != 0u) {
      return; // not a participant, or already local
    }
    row.local_mask = static_cast<std::uint16_t>(row.local_mask | mask);
    pop(m_remote_id_to_row_indices, pid, row_idx);
    push(m_local_id_to_row_indices, pid, row_idx);
  }

  /** @brief Mark a participant of a row as residing on another rank; free
   *  the row when no participant remains on this rank. */
  void mark_remote(int pid, RowIndex row_idx) {
    auto &row = m_rows[row_idx];
    auto const mask = row.mask_of(pid);
    if ((row.local_mask & mask) == 0u) {
      return; // the particle is not a local participant of this row
    }
    row.local_mask = static_cast<std::uint16_t>(row.local_mask & ~mask);
    pop(m_local_id_to_row_indices, pid, row_idx);
    if (row.local_mask == 0u) {
      free_row(row_idx);
    } else {
      push(m_remote_id_to_row_indices, pid, row_idx);
    }
  }

  /** @brief Remove a row from the maps of all its participants. */
  void free_row(RowIndex row_idx) {
    auto &row = m_rows[row_idx];
    for_each_distinct(row, [&](int pid) {
      pop(row.is_local(pid) ? m_local_id_to_row_indices
                            : m_remote_id_to_row_indices,
          pid, row_idx);
    });
    row.bond_id = -1;
    row.local_mask = 0u;
    m_free_row_indices.push_back(row_idx);
  }

  /** @brief Index of the row of a bond; a new row with no local participant
   *  if the bond is not stored yet. */
  RowIndex find_or_create_row(BondView const &bond) {
    auto const row_idx = find_row_index(bond.bond_id(), bond.particle_ids());
    return row_idx ? *row_idx : new_row(bond.bond_id(), bond.particle_ids());
  }

  /**
   * @brief Call @p f for each bond of a buffer in the format of
   * @ref BondEncoding.
   * @param n_bonds  Number of bonds to read.
   * @param bonds    Buffer starting with the first bond.
   * @param f        Callable <tt>void(BondView const &)</tt>.
   * @return the rest of the buffer, after the last bond read.
   */
  template <typename F>
  static std::span<const int>
  for_each_encoded(int n_bonds, std::span<const int> bonds, F &&f) {
    for (int i = 0; i < n_bonds; ++i) {
      auto const [bond, next] = BondEncoding::read(bonds);
      f(bond);
      bonds = next;
    }
    return bonds;
  }

public:
  /** @brief All bonds a local particle participates in, owned or not, in
   *  insertion order. */
  auto bonds_of(int pid) const {
    return row_indices_of(pid) |
           std::views::transform(
               [this](RowIndex row_idx) { return m_rows[row_idx].view(); });
  }

  /** @brief The bonds a local particle owns, in insertion order. */
  auto owned(int pid) const {
    return bonds_of(pid) | std::views::filter([pid](BondView const &bond) {
             return bond.owner_id() == pid;
           });
  }

  /** @brief Whether the bond is stored. */
  bool contains(int bond_id, std::span<const int> ids) const {
    return find_row_index(bond_id, ids).has_value();
  }

  /** @brief All rows, including free ones (see @ref BondRow::is_free()). */
  std::span<const BondRow> rows() const { return m_rows; }

  /** @brief Number of bonds. */
  std::size_t size() const { return m_rows.size() - m_free_row_indices.size(); }
  bool empty() const { return size() == 0u; }
  /** @brief Number of local particles with bonds. */
  std::size_t n_particles() const { return m_local_id_to_row_indices.size(); }

  void clear() {
    m_rows.clear();
    m_free_row_indices.clear();
    m_local_id_to_row_indices.clear();
    m_remote_id_to_row_indices.clear();
  }

  /** @brief Whether most rows are free, see @ref compact(). */
  bool should_compact() const {
    return m_free_row_indices.size() > 1024u and
           2u * m_free_row_indices.size() > m_rows.size();
  }

  /** @brief Drop the free rows, which keeps the order of the bonds. */
  void compact() {
    std::vector<RowIndex> new_row_indices(m_rows.size());
    RowIndex n_live = 0u;
    for (std::size_t row_idx = 0u; row_idx < m_rows.size(); ++row_idx) {
      if (not m_rows[row_idx].is_free()) {
        new_row_indices[row_idx] = n_live;
        m_rows[n_live++] = m_rows[row_idx];
      }
    }
    m_rows.resize(n_live);
    m_rows.shrink_to_fit();
    m_free_row_indices.clear();
    for (auto *map :
         {&m_local_id_to_row_indices, &m_remote_id_to_row_indices}) {
      for (auto &[pid, row_indices] : *map) {
        for (auto &row_idx : row_indices) {
          row_idx = new_row_indices[row_idx];
        }
      }
    }
  }

  /**
   * @brief Store a bond.
   *
   * Nothing is stored if the bond is stored already.
   *
   * @param bond_id     Key of the bonded interaction.
   * @param ids         Participants in creation order, owner first.
   * @param local_pids  The distinct participants residing on this rank.
   */
  void add(int bond_id, std::span<const int> ids,
           std::span<const int> local_pids) {
    if (local_pids.empty() or contains(bond_id, ids)) {
      return;
    }
    auto const row_idx = new_row(bond_id, ids);
    for (auto const pid : local_pids) {
      mark_local(pid, row_idx);
    }
  }

  /**
   * @brief Remove a bond, given by its bond id and its participants in
   * creation order.
   * @return whether the bond was stored.
   */
  bool remove(int bond_id, std::span<const int> ids) {
    auto const row_idx = find_row_index(bond_id, ids);
    if (row_idx) {
      free_row(*row_idx);
    }
    return row_idx.has_value();
  }

  /**
   * @brief Remove the bonds of a local particle accepted by a predicate.
   * @param pid   Local particle.
   * @param pred  Callable <tt>bool(BondView const &)</tt>.
   * @return number of removed bonds.
   */
  template <typename Pred> std::size_t remove_if(int pid, Pred &&pred) {
    std::vector<RowIndex> selected;
    for (auto const row_idx : row_indices_of(pid)) {
      if (pred(m_rows[row_idx].view())) {
        selected.push_back(row_idx);
      }
    }
    for (auto const row_idx : selected) {
      free_row(row_idx);
    }
    return selected.size();
  }

  /**
   * @brief Remove the bonds a particle participates in, whether it resides
   * on this rank or not, that are accepted by a predicate. Calling this on
   * all ranks removes the bonds everywhere, without communication.
   * @param pid   Particle.
   * @param pred  Callable <tt>bool(BondView const &)</tt>.
   * @return number of removed bonds.
   */
  template <typename Pred>
  std::size_t remove_bonds_of_if(int pid, Pred &&pred) {
    std::vector<RowIndex> selected;
    // a row is listed under a participant in one of the maps only
    for (auto const *map :
         {&m_local_id_to_row_indices, &m_remote_id_to_row_indices}) {
      if (auto const it = map->find(pid); it != map->end()) {
        for (auto const row_idx : it->second) {
          if (pred(m_rows[row_idx].view())) {
            selected.push_back(row_idx);
          }
        }
      }
    }
    for (auto const row_idx : selected) {
      free_row(row_idx);
    }
    return selected.size();
  }

  /**
   * @brief Remove every bond a particle participates in, whether it resides
   * on this rank or not. Calling this on all ranks removes the bonds of the
   * particle everywhere, without communication.
   * @return number of removed bonds.
   */
  std::size_t remove_bonds_of(int pid) {
    return remove_bonds_of_if(pid, [](BondView const &) { return true; });
  }

  /** @brief Forget a particle that no longer resides on this rank. The
   *  bonds of its partners on this rank are kept. */
  void forget_particle(int pid) {
    auto const row_indices = row_indices_of(pid);
    for (auto const row_idx : row_indices) {
      mark_remote(pid, row_idx);
    }
  }

  /**
   * @brief Move the bonds of a particle into a buffer, e.g. to send them
   * along with the particle to another rank, and forget the particle.
   * Appends the number of bonds, then the bonds in the format of
   * @ref BondEncoding.
   */
  void extract(int pid, std::vector<int> &buffer) {
    copy_to(pid, buffer);
    forget_particle(pid);
  }

  /** @brief Append the bonds of a particle to a buffer, in the format of
   *  @ref extract(). */
  void copy_to(int pid, std::vector<int> &buffer) const {
    auto const &row_indices = row_indices_of(pid);
    buffer.push_back(static_cast<int>(row_indices.size()));
    for (auto const row_idx : row_indices) {
      BondEncoding::append(buffer, m_rows[row_idx].view());
    }
  }

  /**
   * @brief Store the bonds of a particle that arrived on this rank, read
   * from a buffer filled by @ref extract(). Bonds already stored, because
   * a partner resides on this rank, are shared.
   *
   * The whole buffer is validated before anything is stored: a malformed
   * buffer leaves the table unchanged.
   *
   * @return the remainder of the buffer.
   * @throw std::invalid_argument if the buffer is malformed, e.g. holds a
   *        bond @p pid doesn't participate in.
   */
  std::span<const int> insert(int pid, std::span<const int> buffer) {
    if (buffer.empty() or buffer[0] < 0) {
      throw std::invalid_argument("Malformed bond data");
    }
    auto const n_bonds = buffer[0];
    auto const bonds = buffer.subspan(1u);
    // validate all bonds first: a bond the particle doesn't participate in
    // would never be freed, and a malformed buffer must leave the table
    // unchanged
    auto const rest = for_each_encoded(n_bonds, bonds, [pid](auto const &bond) {
      if (not bond.has_participant(pid)) {
        throw std::invalid_argument("Malformed bond data");
      }
    });
    // then mark the particle local in the row of each of its bonds; the row
    // exists already if a partner resides on this rank
    for_each_encoded(n_bonds, bonds, [this, pid](auto const &bond) {
      mark_local(pid, find_or_create_row(bond));
    });
    return rest;
  }
};
