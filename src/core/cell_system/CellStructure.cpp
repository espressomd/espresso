/*
 * Copyright (C) 2010-2026 The ESPResSo project
 * Copyright (C) 2002,2003,2004,2005,2006,2007,2008,2009,2010
 *   Max-Planck-Institute for Polymer Research, Theory Group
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

#include "cell_system/CellStructure.hpp"

#include "cell_system/AtomDecomposition.hpp"
#include "cell_system/HybridDecomposition.hpp"
#include "cell_system/ParticleDecomposition.hpp"
#include "cell_system/RegularDecomposition.hpp"

#include "BoxGeometry.hpp"
#include "LocalBondState.hpp"
#include "LocalBox.hpp"
#include "Particle.hpp"
#include "aosoa_pack.hpp"
#include "cell_system/CellStructureType.hpp"
#include "communication.hpp"
#include "errorhandling.hpp"
#include "ghosts.hpp"
#include "ghosts/HaloExchange.hpp"
#include "integrators/Propagation.hpp"
#include "kokkos_helpers.hpp"
#include "lees_edwards/lees_edwards.hpp"
#include "particle_enumeration.hpp"
#include "particle_node.hpp"
#include "particle_reduction.hpp"
#include "system/System.hpp"

#include <utils/Vector.hpp>
#include <utils/math/int_pow.hpp>
#include <utils/math/sqr.hpp>

#ifdef ESPRESSO_CALIPER
#include "caliper_utils.hpp"
#endif

#include <boost/mpi/collectives/all_reduce.hpp>

#include <omp.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <memory>
#include <numbers>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

CellStructure::~CellStructure() {
  assert(not m_pending_ghost_reduce.has_value() &&
         "~CellStructure: ghost force reduction still in flight at destruction "
         "— ghosts_reduce_forces_finish() was not called");
  clear_local_properties();
  // Kokkos handle can only be freed after all Cabana containers have been freed
  m_kokkos_handle.reset();
}

void CellStructure::clear_local_properties() {
  m_scatter_force.reset();
  m_local_force.reset();
#ifdef ESPRESSO_ROTATION
  m_scatter_torque.reset();
  m_local_torque.reset();
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  m_scatter_dip_fld.reset();
  m_local_dip_fld.reset();
#endif
#ifdef ESPRESSO_NPT
  m_scatter_virial.reset();
  m_local_virial.reset();
#endif
  m_id_to_index.reset();
  m_aosoa.reset();
  m_verlet_list_cabana.reset();
  m_bond_state->clear();
  m_rebuild_verlet_list_cabana = true;
}
void CellStructure::reset_local_bond_lists() { m_bond_state->reset(); }

void CellStructure::set_kokkos_handle(std::shared_ptr<KokkosHandle> handle) {
  m_kokkos_handle = std::move(handle);
  m_bond_state = std::make_unique<LocalBondState>();
}

static auto estimate_max_counts(double pair_cutoff,
                                std::size_t number_of_unique_particles,
                                double local_box_volume,
                                std::size_t num_local_particles) {
  if (std::isinf(pair_cutoff)) {
    return number_of_unique_particles;
  }
  if (pair_cutoff < 0.) {
    pair_cutoff = 0.;
  }
  // Estimate number of neighbors based on local density and cutoff sphere:
  // volume n_neighbors = rho * (4/3) * pi * r^3, where rho = n_particles /
  // volume
  auto const local_density =
      (local_box_volume > 0. && num_local_particles > 0)
          ? static_cast<double>(num_local_particles) / local_box_volume
          : 0.;
  auto const cutoff_sphere_volume =
      (4. / 3.) * std::numbers::pi * Utils::int_pow<3>(pair_cutoff);
  // account for local fluctuations. Empirical.
  auto const fluctuation_factor = 2.;
  auto max_counts = static_cast<std::size_t>(
      std::ceil(fluctuation_factor * local_density * cutoff_sphere_volume));
  std::size_t constexpr threshold_num = 16;
  if (max_counts < threshold_num) {
    max_counts = std::min(threshold_num, number_of_unique_particles);
  }
  return max_counts;
}

void CellStructure::rebuild_local_properties(double const pair_cutoff) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  assert(m_kokkos_handle);
  auto const num_part = get_unique_particles().size();
  auto const &system = get_system();
  auto const local_box_volume = system.local_geo->volume();
  auto max_counts = estimate_max_counts(pair_cutoff, num_part, local_box_volume,
                                        get_num_local_particles_cached());
#ifdef ESPRESSO_COLLISION_DETECTION
  if (system.has_collision_detection_enabled()) {
    // TODO: use other types of Verlet list data structures
    max_counts = num_part * 2ul;
  }
#endif
  if (m_local_force) { // local properties are reallocated
    if (get_local_force().extent(0) == num_part) {
      // Extents unchanged (always the case with a single MPI rank): zero the
      // existing buffers in place instead of freeing and reallocating the
      // O(n_threads * N) ScatterView scratch on every Verlet rebuild.
      reset_local_force_buffers();
      reset_torque_replicas_if_dirty();
      reset_dip_fld_replicas_if_dirty();
    } else {
      Kokkos::realloc(get_local_force(), num_part);
      // underlying View extent changed -> scratch buffers must be rebuilt
      m_scatter_force.emplace(
          Kokkos::Experimental::create_scatter_view(get_local_force()));
#ifdef ESPRESSO_ROTATION
      Kokkos::realloc(get_local_torque(), num_part);
      // underlying View extent changed -> scratch buffers must be rebuilt
      m_scatter_torque.emplace(
          Kokkos::Experimental::create_scatter_view(get_local_torque()));
      m_torque_replicas_dirty = false;
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
      Kokkos::realloc(get_local_dip_fld(), num_part);
      // underlying View extent changed -> scratch buffers must be rebuilt
      m_scatter_dip_fld.emplace(
          Kokkos::Experimental::create_scatter_view(get_local_dip_fld()));
      m_dip_fld_replicas_dirty = false;
#endif
    }
    auto const required_index_size = get_cached_max_local_particle_id() + 1;
    if (get_id_to_index().extent(0) !=
        static_cast<std::size_t>(required_index_size)) {
      Kokkos::realloc(Kokkos::WithoutInitializing, get_id_to_index(),
                      required_index_size);
    }
    kokkos_deep_copy(execution_space{}, get_id_to_index(), -1);
    // Resize particle views using AoSoA_pack's resize method
    m_aosoa->resize(num_part);
    kokkos_deep_copy(execution_space{}, m_aosoa->flags, uint8_t{0});
    m_verlet_list_cabana->reallocData(num_part, max_counts);
  } else { // local properties are initialized
    m_local_force = std::make_unique<ForceType>("local_force", num_part);
    m_scatter_force.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_force));
#ifdef ESPRESSO_ROTATION
    m_local_torque = std::make_unique<ForceType>("local_torque", num_part);
    m_scatter_torque.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_torque));
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
    m_local_dip_fld = std::make_unique<ForceType>("local_dip_fld", num_part);
    m_scatter_dip_fld.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_dip_fld));
#endif
    m_id_to_index = std::make_unique<Kokkos::View<int *, memory_space>>(
        Kokkos::view_alloc(execution_space{}, Kokkos::WithoutInitializing,
                           "id_to_index"),
        get_cached_max_local_particle_id() + 1);
    kokkos_deep_copy(execution_space{}, get_id_to_index(), -1);
    // Create AoSoA_pack and initialize with resize
    m_aosoa = std::make_unique<AoSoA_pack>();
    m_aosoa->resize(num_part);
    kokkos_deep_copy(execution_space{}, m_aosoa->flags, uint8_t{0});

    m_verlet_list_cabana =
        std::make_unique<ListType>(0ul, num_part, max_counts);
  }
#ifdef ESPRESSO_NPT
  if (not m_local_virial) {
    m_local_virial = std::make_unique<VirialType>("local_virial");
    m_scatter_virial.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_virial));
  } else {
    reset_virial_replicas_if_dirty();
  }
#endif
}

/** @brief Check one value per 4 KiB page, cheap enough for every step. */
[[maybe_unused]] static bool
sampled_values_are_zero(std::span<double const> values) {
  for (std::size_t i = 0u; i < values.size(); i += 512u) {
    if (values[i] != 0.) {
      return false;
    }
  }
  return true;
}

void CellStructure::reset_local_force_buffers() {
  kokkos_deep_copy(execution_space{}, get_local_force(), 0.);
  assert(
      sampled_values_are_zero(kokkos_scatter_view_replicas(*m_scatter_force)));
}

void CellStructure::contribute_and_reset_force_replicas() {
  kokkos_contribute_and_zero_replicas(get_local_force(), *m_scatter_force);
}

void CellStructure::reset_torque_replicas_if_dirty() {
#ifdef ESPRESSO_ROTATION
  if (m_torque_replicas_dirty) {
    kokkos_deep_copy(execution_space{}, get_local_torque(), 0.);
    m_scatter_torque->reset();
    m_torque_replicas_dirty = false;
  }
#endif
}

void CellStructure::reset_dip_fld_replicas_if_dirty() {
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  if (m_dip_fld_replicas_dirty) {
    kokkos_deep_copy(execution_space{}, get_local_dip_fld(), 0.);
    m_scatter_dip_fld->reset();
    m_dip_fld_replicas_dirty = false;
  }
#endif
}

void CellStructure::reset_virial_replicas_if_dirty() {
#ifdef ESPRESSO_NPT
  if (m_virial_replicas_dirty) {
    kokkos_deep_copy(execution_space{}, get_local_virial(), 0.);
    m_scatter_virial->reset();
    m_virial_replicas_dirty = false;
  }
#endif
}

void CellStructure::reset_local_properties() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  reset_local_force_buffers();
  reset_torque_replicas_if_dirty();
  reset_dip_fld_replicas_if_dirty();
  reset_virial_replicas_if_dirty();
  kokkos_deep_copy(execution_space{}, get_aosoa().flags, uint8_t{0});
}

namespace {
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

/**
 * @brief Sort the entries <tt>[begin, end)</tt> of a bond list by the row
 * of the bond table they were taken from, so that the order of the bonds
 * of a particle doesn't depend on the order in which threads stored them.
 * Particles own few bonds, so an insertion sort is used.
 */
template <std::size_t N>
void sort_entries(LocalBondList<N> &bonds, std::vector<std::uint32_t> &rows,
                  int begin, int end) {
  assert(0 <= begin and begin <= end);
  auto const first = static_cast<std::size_t>(begin);
  auto const last = static_cast<std::size_t>(end);
  for (auto i = first + 1u; i < last; ++i) {
    for (auto j = i; j > first and rows[j - 1u] > rows[j]; --j) {
      std::swap(rows[j - 1u], rows[j]);
      std::swap(at(bonds.ids, j - 1u), at(bonds.ids, j));
      for (std::size_t col = 0u; col < N; ++col) {
        std::swap(at(bonds.list, j - 1u, col), at(bonds.list, j, col));
      }
    }
  }
}
} // namespace

void CellStructure::build_local_bond_lists() {
  // Every bond enters the lists once, on the rank of its owner. The bonds
  // are sorted by the index of their owner, so that the bond loops access
  // the particle data in memory order, and the bonds of a particle by their
  // row in the bond table, so that the order doesn't depend on the number
  // of threads. The rows of the bond table are scanned linearly: every bond
  // is classified and counted per owner, the counts are turned into
  // offsets, the bonds are stored at the offsets of their owner, and the
  // few bonds of every particle are put in order.
  using execution_space = LocalBondState::execution_space;
  using Policy = Kokkos::RangePolicy<execution_space>;
  auto &bs = *m_bond_state;
  auto const &bond_table = m_bond_table;
  if (bond_table.empty()) {
    // nothing to scan, e.g. in systems without bonds
    bs.pairs.resize(0);
    bs.angles.resize(0);
    bs.dihedrals.resize(0);
    return;
  }
  auto const table_rows = bond_table.rows();
  auto const n_table_rows = table_rows.size();
  auto const n_part = m_unique_particles.size();
  // Reading the raw data keeps the message formatting of the Kokkos bounds
  // check out of the paths of the static analyzer, which reports a false
  // positive there (see LocalBondList::add_new_bond).
  auto const *const index_of = get_id_to_index().data();
  auto const n_ids = get_id_to_index().extent(0);
  // A bond is evaluated if it has partners, which all are local or ghost
  // particles, i.e. have an index.
  auto const has_partners_here = [index_of, n_ids](BondRecord const &bond) {
    auto const partner_ids = bond.partner_ids();
    return not partner_ids.empty() and
           std::ranges::all_of(partner_ids, [index_of, n_ids](int pid) {
             return pid >= 0 and static_cast<std::size_t>(pid) < n_ids and
                    index_of[pid] != -1;
           });
  };
  // A bond is evaluated on the rank of its owner, i.e. its first particle.
  auto const is_owned_here = [](BondRow const &row) {
    return not row.is_free() and row.n >= 2u and (row.local_mask & 1u) != 0u;
  };

  for (auto *view : {&bs.counts, &bs.cursors}) {
    if (view->extent(0) < n_part) {
      *view = LocalBondState::CountsType(
          Kokkos::view_alloc(execution_space{}, Kokkos::WithoutInitializing,
                             "bond_counts"),
          n_part);
    }
  }
  auto const &counts = bs.counts;
  auto const &cursors = bs.cursors;
  auto const particle_range = std::make_pair(std::size_t{0}, n_part);
  Kokkos::deep_copy(execution_space{},
                    Kokkos::subview(counts, particle_range, Kokkos::ALL), 0);
  auto &row_owner = bs.row_owner;
  auto &row_kind = bs.row_kind;
  row_owner.resize(n_table_rows);
  row_kind.resize(n_table_rows);

  // classify the rows and count the bonds of every owner
  int n_unresolved = 0;
  Kokkos::parallel_reduce(
      "classify_local_bonds", Policy(std::size_t{0}, n_table_rows),
      [&](std::size_t const r, int &unresolved) {
        auto const &row = table_rows[r];
        row_kind[r] = LocalBondState::not_evaluated;
        if (not is_owned_here(row)) {
          return;
        }
        if (not has_partners_here(row.record())) {
          ++unresolved;
          return;
        }
        auto const owner = index_of[row.ids[0]];
        assert(owner >= 0 and static_cast<std::size_t>(owner) < n_part);
        auto const kind = static_cast<std::size_t>(row.n) - 2u;
        row_owner[r] = owner;
        row_kind[r] = static_cast<std::uint8_t>(kind);
        Kokkos::atomic_inc(&at(counts, static_cast<std::size_t>(owner), kind));
      },
      n_unresolved);

  // offsets of the bonds of every owner
  std::array<int, 3> n_entries{};
  for (std::size_t k = 0u; k < 3u; ++k) {
    Kokkos::parallel_scan(
        "offset_local_bonds", Policy(std::size_t{0}, n_part),
        [&counts, k](std::size_t const i, int &offset, bool const is_final) {
          auto const n_bonds = at(counts, i, k);
          if (is_final) {
            at(counts, i, k) = offset;
          }
          offset += n_bonds;
        },
        n_entries[k]);
  }
  Kokkos::deep_copy(execution_space{},
                    Kokkos::subview(cursors, particle_range, Kokkos::ALL),
                    Kokkos::subview(counts, particle_range, Kokkos::ALL));
  bs.pairs.resize(n_entries[0]);
  bs.angles.resize(n_entries[1]);
  bs.dihedrals.resize(n_entries[2]);
  for (std::size_t k = 0u; k < 3u; ++k) {
    bs.entry_row[k].resize(static_cast<std::size_t>(n_entries[k]));
  }

  // store the bonds at the offsets of their owner
  Kokkos::parallel_for(
      "fill_local_bonds", Policy(std::size_t{0}, n_table_rows),
      [&](std::size_t const r) {
        if (row_kind[r] == LocalBondState::not_evaluated) {
          return;
        }
        auto const kind = static_cast<std::size_t>(row_kind[r]);
        auto const owner = static_cast<std::size_t>(row_owner[r]);
        auto const &row = table_rows[r];
        auto const index = static_cast<std::size_t>(
            Kokkos::atomic_fetch_add(&at(cursors, owner, kind), 1));
        bs.entry_row[kind][index] = static_cast<std::uint32_t>(r);
        auto const fill = [&](auto &bonds) {
          for (std::size_t col = 0u; col < row.n; ++col) {
            at(bonds.list, index, col) = index_of[row.ids[col]];
          }
          at(bonds.ids, index) = row.bond_id;
        };
        switch (kind) {
        case 0:
          fill(bs.pairs);
          break;
        case 1:
          fill(bs.angles);
          break;
        default:
          fill(bs.dihedrals);
          break;
        }
      });

  // put the bonds of every owner in the order of the bond table
  Kokkos::parallel_for("sort_local_bonds", Policy(std::size_t{0}, n_part),
                       [&](std::size_t const i) {
                         sort_entries(bs.pairs, bs.entry_row[0],
                                      at(counts, i, 0), at(cursors, i, 0));
                         sort_entries(bs.angles, bs.entry_row[1],
                                      at(counts, i, 1), at(cursors, i, 1));
                         sort_entries(bs.dihedrals, bs.entry_row[2],
                                      at(counts, i, 2), at(cursors, i, 2));
                       });
  Kokkos::fence();

  if (n_unresolved != 0) {
    for (auto const &row : table_rows) {
      if (is_owned_here(row) and not has_partners_here(row.record())) {
        bond_resolution_error(row.record().partner_ids());
      }
    }
  }
}

void CellStructure::set_index_map() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  auto &unique_particles = m_unique_particles;
  unique_particles.clear();
  unique_particles.resize(count_local_particles());
  std::unordered_set<int> registered_index{};
  using execution_space = Kokkos::DefaultHostExecutionSpace;
  int n_threads = execution_space().concurrency();

  // one cache line per thread: the maximal id is written on every particle,
  // so packing the per-thread values into shared cache lines makes the
  // sweep bounce lines between L3 domains
  struct alignas(64) PerThreadCounts {
    int max_id = 0;
  };
  std::vector<PerThreadCounts> thread_counts(n_threads);

  enumerate_local_particles(*this, [&unique_particles, &thread_counts](
                                       std::size_t index, Particle &p) {
    unique_particles[index] = &p;
    auto &counts = thread_counts[omp_get_thread_num()];
    counts.max_id = std::max(p.id(), counts.max_id);
  });
  Kokkos::fence();
  int max_id = 0;
  for (auto const &counts : thread_counts) {
    max_id = std::max(counts.max_id, max_id);
  }
  for (auto &p : ghost_particles()) {
    auto const *local_particle = get_local_particle(p.id());
    if (not local_particle or not local_particle->is_ghost()) {
      continue;
    }
    if (registered_index.contains(p.id())) {
      continue;
    }
    registered_index.insert(p.id());
    unique_particles.emplace_back(&p);
    max_id = std::max(p.id(), max_id);
  }
  registered_index.clear();
  m_cached_max_local_particle_id = max_id;
  m_num_local_particles_cached = unique_particles.size();
}

CellStructure::CellStructure(BoxGeometry const &box)
    : m_decomposition{std::make_unique<AtomDecomposition>(box)} {}

void CellStructure::check_particle_index() const {
  auto const max_id = get_max_local_particle_id();

  for (auto const &p : local_particles()) {
    auto const id = p.id();

    if (id < 0 or id > max_id) {
      throw std::runtime_error("Particle id out of bounds.");
    }

    if (get_local_particle(id) != &p) {
      throw std::runtime_error("Invalid local particle index entry.");
    }
  }

  /* checks: local particle id */
  std::size_t local_part_cnt = 0u;
  for (int n = 0; n < get_max_local_particle_id() + 1; n++) {
    if (get_local_particle(n) != nullptr) {
      local_part_cnt++;
      if (get_local_particle(n)->id() != n) {
        throw std::runtime_error("local_particles part has corrupted id.");
      }
    }
  }

  if (local_part_cnt != local_particles().size()) {
    throw std::runtime_error(
        std::to_string(local_particles().size()) + " parts in cells but " +
        std::to_string(local_part_cnt) + " parts in local_particles");
  }
}

void CellStructure::check_particle_sorting() const {
  for (auto cell : decomposition().local_cells()) {
    for (auto const &p : cell->particles()) {
      if (particle_to_cell(p) != cell) {
        throw std::runtime_error("misplaced particle with id " +
                                 std::to_string(p.id()));
      }
    }
  }
}

void CellStructure::remove_particle(int id) {
  // Every rank that stores a bond of the particle knows that the particle
  // takes part in it, whether the particle resides here or not: the bonds
  // are removed on all ranks without communication.
  m_bond_table.remove_bonds_of(id);

  // Locate the particle via the index instead of scanning all local
  // particles. Real particles take precedence over ghosts in the index
  // (ghosts only fill otherwise empty entries), so a ghost entry means the
  // particle is not stored on this rank.
  auto *const p = get_local_particle(id);
  if (p == nullptr or p->is_ghost()) {
    return;
  }

  auto const holds = [p](Cell *cell) {
    if (cell == nullptr) {
      return false;
    }
    auto &parts = cell->particles();
    return parts.begin() <= p and p < parts.end();
  };
  // The cell computed from the position is right unless the particle moved
  // across a cell boundary since the last resort; then fall back to checking
  // each local cell's storage range, which is O(cells), not O(particles).
  auto *cell = particle_to_cell(*p);
  if (not holds(cell)) {
    auto const cells = decomposition().local_cells();
    auto const found = std::ranges::find_if(cells, holds);
    assert(found != cells.end());
    cell = *found;
  }

  // ParticleList::erase() moves the last element into the freed slot, so
  // only that element's index entry needs updating.
  auto &parts = cell->particles();
  auto const it = parts.erase(p);
  update_particle_index(id, nullptr);
  if (it != parts.end()) {
    update_particle_index(*it);
  }
}

Particle *CellStructure::add_local_particle(Particle &&p) {
  auto const sort_cell = particle_to_cell(p);
  if (sort_cell) {
    return std::addressof(
        append_indexed_particle(sort_cell->particles(), std::move(p)));
  }

  return {};
}

Particle *CellStructure::add_particle(Particle &&p) {
  auto const sort_cell = particle_to_cell(p);
  /* There is always at least one cell, so if the particle
   * does not belong to a cell on this node we can put it there. */
  auto cell = sort_cell ? sort_cell : decomposition().local_cells()[0];

  /* If the particle isn't local a global resort may be
   * needed, otherwise a local resort if sufficient. */
  set_resort_particles(sort_cell ? Cells::RESORT_LOCAL : Cells::RESORT_GLOBAL);

  return std::addressof(
      append_indexed_particle(cell->particles(), std::move(p)));
}

int CellStructure::get_max_local_particle_id() const {
  auto it = std::ranges::find_if(std::ranges::views::reverse(m_particle_index),
                                 [](auto const *p) { return p != nullptr; });

  return (it != m_particle_index.rend()) ? (*it)->id() : -1;
}

#ifdef ESPRESSO_COLLISION_DETECTION
void CellStructure::discard_new_bonds() { m_bond_state->discard_new_bonds(); }
void CellStructure::add_new_bond(int bond_id,
                                 std::vector<int> const &particle_ids) {
  m_bond_state->add_new_bond(bond_id, particle_ids, get_id_to_index());
}
void CellStructure::merge_new_bonds() { m_bond_state->merge_new_bonds(); }
#endif // ESPRESSO_COLLISION_DETECTION

void CellStructure::remove_all_particles() {
  for (auto cell : decomposition().local_cells()) {
    cell->particles().clear();
  }

  m_particle_index.clear();
  reset_local_bond_lists();
  clear_particle_node();
  m_bond_table.clear();
  get_system().on_particle_change();
}

/* Map the data parts flags from cells to those used internally
 * by the ghost communication */
unsigned map_data_parts(unsigned data_parts) {
  using namespace Cells;

  /* clang-format off */
  return GHOSTTRANS_NONE
         | ((data_parts & DATA_PART_PROPERTIES) ? GHOSTTRANS_PROPRTS : 0u)
         | ((data_parts & DATA_PART_POSITION) ? GHOSTTRANS_POSITION : 0u)
         | ((data_parts & DATA_PART_MOMENTUM) ? GHOSTTRANS_MOMENTUM : 0u)
         | ((data_parts & DATA_PART_FORCE) ? GHOSTTRANS_FORCE : 0u)
#ifdef ESPRESSO_BOND_CONSTRAINT
         | ((data_parts & DATA_PART_RATTLE) ? GHOSTTRANS_RATTLE : 0u)
#endif
#ifdef ESPRESSO_ROTATION
         | ((data_parts & DATA_PART_QUAT) ? GHOSTTRANS_QUAT : 0u)
         | ((data_parts & DATA_PART_TORQUE) ? GHOSTTRANS_TORQUE : 0u)
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
         | ((data_parts & DATA_PART_DIPFLD) ? GHOSTTRANS_DIPFLD : 0u)
#endif
      ;
  /* clang-format on */
}

void CellStructure::ghosts_count() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, GHOSTTRANS_PARTNUM,
      {GhostComm::Direction::Push, GhostComm::Combine::Overwrite},
      m_ghost_buffers);
}

void CellStructure::ghosts_update(unsigned data_parts) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  auto const parts = map_data_parts(data_parts);
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, parts,
      {GhostComm::Direction::Push, GhostComm::Combine::Overwrite},
      m_ghost_buffers);
}

void CellStructure::ghosts_reduce_forces() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo,
      get_system().get_force_reduce_ghost_flags(),
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add}, m_ghost_buffers);
}

#ifdef ESPRESSO_CALIPER
// caliper annotation for split phase ghost forces reduction
static cali_id_t ghost_reduce_async_attr() {
  static const cali_id_t id =
      espresso_cali_active()
          ? cali_create_attribute("ghosts_reduce_forces_async",
                                  CALI_TYPE_STRING,
                                  CALI_ATTR_ASVALUE | CALI_ATTR_SCOPE_THREAD)
          : CALI_INV_ID;
  return id;
}
#endif // ESPRESSO_CALIPER

void CellStructure::ghosts_reduce_forces_start() {
  assert(not m_pending_ghost_reduce.has_value() &&
         "ghosts_reduce_forces_start: a reduction is already in flight");
  // BEGIN fires only after emplace succeeds so a throwing start cannot
  // leave the Caliper region open without a matching END.
  m_pending_ghost_reduce.emplace(GhostComm::halo_exchange_start(
      *decomposition().halo_plan(), *get_system().box_geo,
      get_system().get_force_reduce_ghost_flags(),
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add},
      m_ghost_buffers));
#ifdef ESPRESSO_CALIPER
  if (auto id = ghost_reduce_async_attr(); id != CALI_INV_ID)
    cali_begin_string(id, "in_flight");
#endif
}

void CellStructure::ghosts_reduce_forces_finish() {
  assert(m_pending_ghost_reduce.has_value() &&
         "ghosts_reduce_forces_finish: no reduction is in flight");
  try {
    GhostComm::halo_exchange_finish(*m_pending_ghost_reduce);
  } catch (...) {
    // A failed finish cannot be retried: the exchange state is half-consumed
    // (some requests waited, some buffers unpacked). Drop the pending state so
    // a later finish attempt (e.g. the ReduceGuard in integrate.cpp) does not
    // re-run MPI waits on completed requests.
    m_pending_ghost_reduce.reset();
#ifdef ESPRESSO_CALIPER
    if (auto id = ghost_reduce_async_attr(); id != CALI_INV_ID)
      cali_end(id);
#endif
    throw;
  }
#ifdef ESPRESSO_CALIPER
  // END before reset so the region is closed before the optional is cleared.
  if (auto id = ghost_reduce_async_attr(); id != CALI_INV_ID)
    cali_end(id);
#endif
  m_pending_ghost_reduce.reset();
}
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
void CellStructure::ghosts_reduce_dipole_field() {
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, GHOSTTRANS_DIPFLD,
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add}, m_ghost_buffers);
}
#endif
#ifdef ESPRESSO_BOND_CONSTRAINT
void CellStructure::ghosts_reduce_rattle_correction() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, GHOSTTRANS_RATTLE,
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add}, m_ghost_buffers);
}
#endif

namespace {
/**
 * @brief Apply a @ref ParticleChange to a particle index.
 */
struct UpdateParticleIndexVisitor {
  CellStructure *cs;

  void operator()(RemovedParticle rp) const {
    cs->update_particle_index(rp.id, nullptr);
  }
  void operator()(ModifiedList mp) const { cs->update_particle_index(mp.pl); }
};
} // namespace

void CellStructure::resort_particles(bool global_flag) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  assert(not m_pending_ghost_reduce.has_value() &&
         "resort_particles: ghost force reduction is still in flight — "
         "call ghosts_reduce_forces_finish() first");
  invalidate_ghosts();

  std::vector<ParticleChange> diff;

  // the bonds of the particles moving to another rank travel with them
  struct BondMigration final : public ParticleMigration {
    BondTable &bond_table;
    explicit BondMigration(BondTable &table) : bond_table{table} {}
    void pack(int pid, std::vector<int> &buffer) override {
      bond_table.extract(pid, buffer);
    }
    std::span<const int> unpack(int pid, std::span<const int> buffer) override {
      return bond_table.insert(pid, buffer);
    }
  } bond_migration{m_bond_table};
  m_decomposition->resort(global_flag, diff, bond_migration);

  for (auto d : diff) {
    std::visit(UpdateParticleIndexVisitor{this}, d);
  }

  // Migration frees the rows of the bonds that left this rank: drop the
  // free rows of the bond table when they dominate, so that its memory
  // does not depend on the largest number of bonds ever held.
  if (m_bond_table.should_compact()) {
    m_bond_table.compact();
  }

  auto const &lebc = get_system().box_geo->lees_edwards_bc();
  m_rebuild_verlet_list = true;
  m_rebuild_verlet_list_cabana = true;
  m_le_pos_offset_at_last_resort = lebc.pos_offset;

#ifdef ESPRESSO_ADDITIONAL_CHECKS
  // A failed check is reported as a runtime error: throwing on a single rank
  // would leave the other ranks blocked in the next collective call.
  try {
    check_particle_index();
    check_particle_sorting();
  } catch (std::exception const &err) {
    runtimeErrorMsg() << err.what();
  }
#endif
}

void CellStructure::set_atom_decomposition() {
  auto &system = get_system();
  auto &local_geo = *system.local_geo;
  auto const &box_geo = *system.box_geo;
  set_particle_decomposition(
      std::make_unique<AtomDecomposition>(::comm_cart, box_geo));
  m_type = CellStructureType::NSQUARE;
  local_geo.set_cell_structure_type(m_type);
  system.on_cell_structure_change();
}

void CellStructure::set_regular_decomposition(
    double range, std::optional<std::pair<int, int>> fully_connected_boundary) {
  auto &system = get_system();
  auto &local_geo = *system.local_geo;
  auto const &box_geo = *system.box_geo;
  set_particle_decomposition(std::make_unique<RegularDecomposition>(
      ::comm_cart, range, box_geo, local_geo, fully_connected_boundary));
  m_type = CellStructureType::REGULAR;
  local_geo.set_cell_structure_type(m_type);
  system.on_cell_structure_change();
}

void CellStructure::set_hybrid_decomposition(double cutoff_regular,
                                             std::set<int> n_square_types) {
  auto &system = get_system();
  auto &local_geo = *system.local_geo;
  auto const &box_geo = *system.box_geo;
  set_particle_decomposition(std::make_unique<HybridDecomposition>(
      ::comm_cart, cutoff_regular, m_verlet_skin,
      [&system]() { return system.get_global_ghost_flags(); }, box_geo,
      local_geo, n_square_types));
  m_type = CellStructureType::HYBRID;
  local_geo.set_cell_structure_type(m_type);
  system.on_cell_structure_change();
}

void CellStructure::set_verlet_skin(double value) {
  assert(value >= 0.);
  m_verlet_skin = value;
  m_verlet_skin_set = true;
  m_rebuild_verlet_list_cabana = true;
  get_system().on_verlet_skin_change();
}

void CellStructure::set_verlet_skin_heuristic() {
  assert(not is_verlet_skin_set());
  auto const max_cut = get_system().maximal_cutoff();
  if (max_cut <= 0.) {
    throw std::runtime_error(
        "cannot automatically determine skin, please set it manually");
  }
  /* maximal skin that can be used without resorting is the maximal
   * range of the cell system minus what is needed for interactions. */
  auto const max_range = std::ranges::min(max_cutoff());
  auto const new_skin = std::min(0.4 * max_cut, max_range - max_cut);
  set_verlet_skin(new_skin);
}

void CellStructure::update_ghosts_and_resort_particle(unsigned data_parts) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  /* data parts that are only updated on resort */
  auto constexpr resort_only_parts = Cells::DATA_PART_PROPERTIES;

  auto const global_resort = boost::mpi::all_reduce(
      ::comm_cart, m_resort_particles, std::bit_or<unsigned>());

  if (global_resort != Cells::RESORT_NONE) {
    auto const do_global_resort = (global_resort & Cells::RESORT_GLOBAL) != 0;

    /* Resort cell system */
    resort_particles(do_global_resort);
    ghosts_count();
    ghosts_update(data_parts);

    /* Add the ghost particles to the index if we don't already
     * have them. */
    for (auto &p : ghost_particles()) {
      if (get_local_particle(p.id()) == nullptr) {
        update_particle_index(p.id(), &p);
      }
    }

    /* Particles are now sorted */
    clear_resort_particles();
  } else {
    /* Communication step: ghost information */
    ghosts_update(data_parts & ~resort_only_parts);
  }
}

bool CellStructure::check_resort_required(
    Utils::Vector3d const &additional_offset) const {
  auto const lim = Utils::sqr(m_verlet_skin / 2.) - additional_offset.norm2();

  auto add_partial = [lim](bool &result, Particle const &p) {
    if ((p.pos() - p.pos_at_last_verlet_update()).norm2() > lim) {
      result = true;
    }
  };

  auto reduce_op = [](bool &acc, bool const &val) { acc |= val; };

  return reduce_over_local_particles<bool>(*this, add_partial, reduce_op);
}
