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

#pragma once

#include "cell_system/ParticleDecomposition.hpp"

#include "BondTable.hpp"
#include "BoxGeometry.hpp"
#include "LocalBox.hpp"
#include "Particle.hpp"
#include "ParticleList.hpp"
#include "ParticleRange.hpp"
#include "algorithm/link_cell.hpp"
#include "bond_error.hpp"
#include "cell_system/Cell.hpp"
#include "cell_system/CellStructureType.hpp"
#include "cell_system/LocalBondState.hpp"
#include "config/config.hpp"
#include "custom_verlet_list.hpp"
#include "ghosts.hpp"
#include "ghosts/HaloExchange.hpp"
#include "system/Leaf.hpp"

#include <utils/Vector.hpp>

#include <boost/container/static_vector.hpp>
#include <boost/iterator/indirect_iterator.hpp>
#include <boost/range/algorithm/transform.hpp>

#include <Cabana_Core.hpp>
#include <Cabana_NeighborList.hpp>
#include <Kokkos_Core.hpp>
#include <Kokkos_ScatterView.hpp>

#include <algorithm>
#include <array>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <iterator>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef ESPRESSO_CALIPER
#include <caliper/cali.h>
#endif

// forward declarations
struct KokkosHandle;

template <typename Callable>
concept ParticleCallback = requires(Callable c, Particle &p) {
  { c(p) } -> std::same_as<void>;
};

namespace Cells {
enum Resort : unsigned {
  RESORT_NONE = 0u,
  RESORT_LOCAL = 1u,
  RESORT_GLOBAL = 2u
};

/**
 * @brief Flags to select particle parts for communication.
 */
enum DataPart : unsigned {
  DATA_PART_NONE = 0u,       /**< Nothing */
  DATA_PART_PROPERTIES = 1u, /**< Particle::p */
  DATA_PART_POSITION = 2u,   /**< Particle::r */
  DATA_PART_MOMENTUM = 8u,   /**< Particle::m */
  DATA_PART_FORCE = 16u,     /**< Particle::f */
#ifdef ESPRESSO_BOND_CONSTRAINT
  DATA_PART_RATTLE = 32u, /**< Particle::rattle */
#endif
#ifdef ESPRESSO_ROTATION
  DATA_PART_QUAT = 128u,   /**< orientation quaternion (pushed with position) */
  DATA_PART_TORQUE = 256u, /**< torque (reduced with force) */
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  DATA_PART_DIPFLD = 512u, /**< Particle::dip_fld */
#endif
#ifdef ESPRESSO_BOND_CONSTRAINT
  /** Particle::pos_last_time_step (pushed with position, needed by RATTLE) */
  DATA_PART_POS_LAST = 1024u,
#endif
};
} // namespace Cells

/**
 * @brief Map the data parts flags from cells to those
 *        used internally by the ghost communication.
 *
 * @param data_parts data parts flags
 * @return ghost communication flags
 */
unsigned map_data_parts(unsigned data_parts);

namespace Cells {
inline ParticleRange particles(std::span<Cell *const> cells) {
  /* Find first non-empty cell */
  auto first_non_empty = std::ranges::find_if(
      cells, [](const Cell *c) { return not c->particles().empty(); });

  return {CellParticleIterator(first_non_empty, cells.end()),
          CellParticleIterator(cells.end())};
}
} // namespace Cells

/**
 * @brief Distance vector and length handed to pair kernels.
 */
struct Distance {
  explicit Distance(Utils::Vector3d const &vec21)
      : vec21(vec21), dist2(vec21.norm2()) {}

  Utils::Vector3d vec21;
  double dist2;
};

namespace detail {
// NOLINTNEXTLINE(bugprone-exception-escape)
struct MinimalImageDistance {
  BoxGeometry const box;

  Distance operator()(Particle const &p1, Particle const &p2) const {
    return Distance(box.get_mi_vector(p1.pos(), p2.pos()));
  }
};

struct EuclidianDistance {
  Distance operator()(Particle const &p1, Particle const &p2) const {
    return Distance(p1.pos() - p2.pos());
  }
};
} // namespace detail

/** Describes a cell structure / cell system. Contains information
 *  about the communication of cell contents (particles, ghosts, ...)
 *  between different nodes and the relation between particle
 *  positions and the cell system. All other properties of the cell
 *  system which are not common between different cell systems have to
 *  be stored in separate structures.
 */
class CellStructure : public System::Leaf<CellStructure> {
public:
  static constexpr auto vector_length = 1;
  using memory_space = Kokkos::HostSpace;
  using execution_space = Kokkos::DefaultHostExecutionSpace;
  struct AoSoA_pack;
  using ForceType =
      Kokkos::View<double *[3], Kokkos::LayoutRight, memory_space>;
  using VirialType = Kokkos::View<double[3], Kokkos::LayoutRight, memory_space>;
  using ScatterForce =
      Kokkos::Experimental::ScatterView<double *[3], Kokkos::LayoutRight,
                                        memory_space>;
  using ScatterVirial =
      Kokkos::Experimental::ScatterView<double[3], Kokkos::LayoutRight,
                                        memory_space>;
  using ListAlgorithm = Cabana::HalfNeighborTag;
  using ListType =
      CustomVerletList<memory_space, ListAlgorithm, Cabana::VerletLayout2D,
                       Cabana::TeamVectorOpTag>;

private:
  /** The local id-to-particle index */
  std::vector<Particle *> m_particle_index;
  /** Implementation of the primary particle decomposition */
  std::unique_ptr<ParticleDecomposition> m_decomposition;
  /** Active type in m_decomposition */
  CellStructureType m_type = CellStructureType::NSQUARE;
  /** One of @ref Cells::Resort, announces the level of resort needed.
   */
  unsigned m_resort_particles = Cells::RESORT_NONE;
  bool m_verlet_skin_set = false;
  bool m_rebuild_verlet_list = true;
  /** Whether the local properties of the Cabana path (particle index,
   *  AoSoA, id-to-index map, flat bond lists and Verlet list) must be
   *  rebuilt at the next force calculation. Whether the Verlet list was
   *  filled is tracked by @c m_verlet_list_cabana_filled. */
  bool m_local_properties_stale = true;
  /** Whether the last Cabana rebuild filled the Verlet list. */
  bool m_verlet_list_cabana_filled = false;
  std::vector<std::pair<Particle *, Particle *>> m_verlet_list;
  double m_le_pos_offset_at_last_resort = 0.;
  /** @brief Verlet list skin. */
  double m_verlet_skin = 0.;
  double m_verlet_reuse = 0.;
  int m_cached_max_local_particle_id = 0;
  std::size_t m_num_local_particles_cached = 0;
  int m_max_id = 0;
  std::unique_ptr<Kokkos::View<int *, memory_space>> m_id_to_index;
  std::unique_ptr<ForceType> m_local_force;
  /**
   * @brief Scatter view of @c m_local_force. Its replicas are all-zero
   * outside of a force calculation: they are zero-filled on creation, and
   * every reduction (@ref contribute_and_reset_force_replicas) zeroes them.
   */
  std::optional<ScatterForce> m_scatter_force;
#ifdef ESPRESSO_ROTATION
  std::unique_ptr<ForceType> m_local_torque;
  std::optional<ScatterForce> m_scatter_torque;
  /**
   * @brief True if a kernel may have written to @c m_scatter_torque since
   * the last reset. Cleared by the resets; when false, the torque buffers
   * are known to be all-zero and their O(n_threads * N) zeroing and
   * reduction can be skipped.
   */
  bool m_torque_replicas_dirty = false;
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  std::unique_ptr<ForceType> m_local_dip_fld;
  std::optional<ScatterForce> m_scatter_dip_fld;
  /** @brief Same contract as @c m_torque_replicas_dirty, for dipole fields. */
  bool m_dip_fld_replicas_dirty = false;
#endif
#ifdef ESPRESSO_NPT
  std::unique_ptr<VirialType> m_local_virial;
  std::optional<ScatterVirial> m_scatter_virial;
  /** @brief Same contract as @c m_torque_replicas_dirty, for the virial. */
  bool m_virial_replicas_dirty = false;
#endif
  std::unique_ptr<LocalBondState> m_bond_state;
  /** @brief Every bond with at least one participant on this rank. */
  BondTable m_bond_table;
  std::unique_ptr<ListType> m_verlet_list_cabana;
  /**
   * @brief Persistent per-neighbor buffer pool for ghost exchanges.
   *
   * Reused across calls to @ref ghosts_count / @ref ghosts_update /
   * @ref ghosts_reduce_forces so that, after the first (warm-up) exchange,
   * the underlying @c std::vector storage is retained and no per-step heap
   * allocation occurs on the hot ghost-communication path.
   *
   * Mutable because the ghost methods are logically const with respect to
   * particle data but mutate this scratch storage.
   */
  mutable GhostComm::ExchangeBuffers m_ghost_buffers;
  /**
   * @brief Scratch cell-pointer list for filtered particle iteration.
   *
   * Used by @c for_each_interior_particle and @c for_each_boundary_particle
   * to hold the filtered subset of local cells.  Declared mutable so that the
   * const-qualified iteration helpers can write to it; not thread-safe — the
   * two filtered passes must not run concurrently (they never do: interior pass
   * completes before the ghost-reduce finish, which precedes the boundary
   * pass).
   */
  mutable std::vector<Cell *> m_filtered_cells_scratch;
  /**
   * @brief In-flight ghost force reduction started by
   *        @ref ghosts_reduce_forces_start.
   *
   * When set, @ref ghosts_reduce_forces_finish must be called before any
   * resort or decomposition change.  Stored as optional so that the
   * unfinished state is detectable at runtime.
   */
  mutable std::optional<GhostComm::GhostExchange> m_pending_ghost_reduce;
  /** particle properties using individual Kokkos Views */
  std::unique_ptr<AoSoA_pack> m_aosoa;
  std::vector<Particle *> m_unique_particles;
  std::shared_ptr<KokkosHandle> m_kokkos_handle;

public:
  CellStructure(BoxGeometry const &box);
  virtual ~CellStructure();

  bool use_verlet_list = true;

  /**
   * @brief Update local particle index.
   *
   * Update the entry for a particle in the local particle
   * index.
   *
   * @param id Entry to update.
   * @param p Pointer to the particle.
   */
  void update_particle_index(int id, Particle *p) {
    assert(id >= 0);
    // cppcheck-suppress assertWithSideEffect
    assert(not p or p->id() == id);

    if (static_cast<unsigned int>(id) >= m_particle_index.size())
      m_particle_index.resize(static_cast<unsigned int>(id + 1));

    m_particle_index[static_cast<unsigned int>(id)] = p;
  }

  /**
   * @brief Update local particle index.
   *
   * Update the entry for a particle in the local particle
   * index.
   *
   * @param p Pointer to the particle.
   */
  void update_particle_index(Particle &p) {
    update_particle_index(p.id(), std::addressof(p));
  }

  /**
   * @brief Update local particle index.
   *
   * @param pl List of particles whose index entries should be updated.
   */
  void update_particle_index(ParticleList &pl) {
    for (auto &p : pl) {
      update_particle_index(p.id(), std::addressof(p));
    }
  }

  /**
   * @brief Clear the particles index.
   */
  void clear_particle_index() { m_particle_index.clear(); }

private:
  /**
   * @brief Append a particle to a list and update this
   *        particle index accordingly.
   * @param pl List to add the particle to.
   * @param p Particle to add.
   */
  Particle &append_indexed_particle(ParticleList &pl, Particle &&p) {
    /* Check if cell may reallocate, in which case the index
     * entries for all particles in this cell have to be
     * updated. */
    auto const may_reallocate = pl.size() >= pl.capacity();
    auto &new_part = pl.insert(std::move(p));

    if (may_reallocate)
      update_particle_index(pl);
    else {
      update_particle_index(new_part);
    }

    return new_part;
  }

public:
  /**
   * @brief Get a local particle by id.
   *
   * @param id Particle to get.
   * @return Pointer to particle if it is local,
   *         nullptr otherwise.
   */
  Particle *get_local_particle(int id) {
    assert(id >= 0);

    if (static_cast<unsigned int>(id) >= m_particle_index.size())
      return nullptr;

    return m_particle_index[static_cast<unsigned int>(id)];
  }

  /** @overload */
  const Particle *get_local_particle(int id) const {
    assert(id >= 0);

    if (static_cast<unsigned int>(id) >= m_particle_index.size())
      return nullptr;

    return m_particle_index[static_cast<unsigned int>(id)];
  }

  /**
   * @brief Get a particle by id if it resides on this rank, i.e. it is
   * local and not a ghost.
   *
   * @param id Particle to get.
   * @return Pointer to particle if it is local and not a ghost,
   *         nullptr otherwise.
   */
  Particle *get_non_ghost_particle(int id) {
    auto *p = get_local_particle(id);
    return (p != nullptr and not p->is_ghost()) ? p : nullptr;
  }

  /** @copydoc get_non_ghost_particle */
  Particle const *get_non_ghost_particle(int id) const {
    auto const *p = get_local_particle(id);
    return (p != nullptr and not p->is_ghost()) ? p : nullptr;
  }

  template <class InputRange, class OutputIterator>
  void get_local_particles(InputRange ids, OutputIterator out) {
    std::ranges::transform(ids, out,
                           [this](int id) { return get_local_particle(id); });
  }

  CellStructureType decomposition_type() const { return m_type; }

  /** Maximal cutoff supported by current cell system. */
  Utils::Vector3d max_cutoff() const { return decomposition().max_cutoff(); }

  /** Maximal pair range supported by current cell system. */
  Utils::Vector3d max_range() const { return decomposition().max_range(); }

  ParticleRange local_particles() const {
    return Cells::particles(decomposition().local_cells());
  }

  ParticleRange ghost_particles() const {
    return Cells::particles(decomposition().ghost_cells());
  }

  std::size_t count_local_particles() const {
    std::size_t count = 0;
    for (auto const &cell : m_decomposition->local_cells()) {
      count += cell->particles().size();
    }
    return count;
  }

  /** @brief whether to use parallel version of @ref for_each_local_particle */
  bool use_parallel_for_each_local_particle() const { return true; }

  /**
   * @brief Run a kernel on all local particles.
   * The kernel is assumed to be thread-safe.
   */
  void for_each_local_particle(ParticleCallback auto &&f,
                               bool parallel = true) const {
    if (parallel and use_parallel_for_each_local_particle()) {
      parallel_for_each_particle_impl(decomposition().local_cells(), f);
      return;
    }
    for (auto &p : local_particles()) {
      f(p);
    }
  }

  /**
   * @brief Run a kernel on interior (non-boundary) local particles only.
   *
   * A cell is interior iff none of its neighbors is a ghost cell
   * (@ref Cell::is_boundary returns false).  This filtered variant uses the
   * same Kokkos parallelization as @ref for_each_local_particle — it builds
   * a filtered cell list and delegates to @c parallel_for_each_particle_impl
   * so that thread-level behavior is identical to the unfiltered path.
   *
   * The kernel is assumed to be thread-safe.
   */
  void for_each_interior_particle(ParticleCallback auto &&f) const {
    auto const all_cells = decomposition().local_cells();
    // Build a filtered list of interior cells (those that are not boundary).
    m_filtered_cells_scratch.clear();
    for (auto *c : all_cells) {
      if (not c->is_boundary())
        m_filtered_cells_scratch.push_back(c);
    }
    if (m_filtered_cells_scratch.empty())
      return;
    std::span<Cell *const> span{m_filtered_cells_scratch};
    if (use_parallel_for_each_local_particle()) {
      parallel_for_each_particle_impl(span, f);
    } else {
      for (auto *c : span)
        for (auto &p : c->particles())
          f(p);
    }
  }

  /**
   * @brief Run a kernel on boundary local particles only.
   *
   * Complement of @c for_each_interior_particle: visits particles in cells
   * where @ref Cell::is_boundary returns true.  Uses the same Kokkos
   * parallelization structure as @ref for_each_local_particle.
   *
   * The kernel is assumed to be thread-safe.
   */
  void for_each_boundary_particle(ParticleCallback auto &&f) const {
    auto const all_cells = decomposition().local_cells();
    // Build a filtered list of boundary cells.
    m_filtered_cells_scratch.clear();
    for (auto *c : all_cells) {
      if (c->is_boundary())
        m_filtered_cells_scratch.push_back(c);
    }
    if (m_filtered_cells_scratch.empty())
      return;
    std::span<Cell *const> span{m_filtered_cells_scratch};
    if (use_parallel_for_each_local_particle()) {
      parallel_for_each_particle_impl(span, f);
    } else {
      for (auto *c : span)
        for (auto &p : c->particles())
          f(p);
    }
  }

  /**
   * @brief Run a kernel on all ghost particles.
   * The kernel is assumed to be thread-safe.
   */
  void for_each_ghost_particle(ParticleCallback auto &&f) const {
    for (auto &p : ghost_particles()) {
      f(p);
    }
  }

private:
  /** Cell system dependent function to find the right cell for a
   *  particle.
   *  \param  p Particle.
   *  \return pointer to cell where to put the particle, nullptr
   *          if the particle does not belong on this node.
   */
  Cell *particle_to_cell(const Particle &p) {
    return decomposition().particle_to_cell(p);
  }
  Cell const *particle_to_cell(const Particle &p) const {
    return decomposition().particle_to_cell(p);
  }

  inline void parallel_for_each_particle_impl(std::span<Cell *const> cells,
                                              ParticleCallback auto &&f) const;

public:
  /**
   * @brief Add a particle.
   *
   * Moves a particle into the cell system. This adds
   * a particle to the local node, irrespective of where
   * it belongs.
   *
   * @param p Particle to add.
   * @return Pointer to the particle in the cell
   *         system.
   */
  Particle *add_particle(Particle &&p);

  /**
   * @brief Add a particle.
   *
   * Moves a particle into the cell system, if it
   * belongs to this node. Otherwise this does not
   * have an effect and the particle is discarded.
   * This can be used to add a particle without
   * knowledge where it should be placed by calling
   * the function on all nodes, it will then add
   * the particle in exactly one place.
   *
   * @param p Particle to add.
   * @return Pointer to particle if it is local, null
   *         otherwise.
   */
  Particle *add_local_particle(Particle &&p);

  /**
   * @brief Remove a particle.
   *
   * Removes a particle and all bonds pointing
   * to it. This is a collective call.
   *
   * @param id Id of particle to remove.
   */
  void remove_particle(int id);

  /**
   * @brief Get the maximal particle id on this node.
   *
   * This returns the highest particle id on
   * this node, or -1 if there are no particles on this node.
   */
  int get_max_local_particle_id() const;
  int get_cached_max_local_particle_id() const {
    return m_cached_max_local_particle_id;
  }
  std::size_t get_num_local_particles_cached() const {
    return m_num_local_particles_cached;
  }
#ifdef ESPRESSO_COLLISION_DETECTION
  /** @brief Forget the bonds registered with @ref add_new_bond() since
   *  the last @ref merge_new_bonds(). */
  void discard_new_bonds();
  /** @brief Register a bond between particles known on this rank for the
   *  flat bond lists (@ref LocalBondState), without rebuilding them. The
   *  bond is evaluated once it is stored by @ref merge_new_bonds(). */
  void add_new_bond(int bond_id, std::vector<int> const &particle_ids);
  /** @brief Store the bonds added with @ref add_new_bond(). */
  void merge_new_bonds();
#endif // ESPRESSO_COLLISION_DETECTION

  /**
   * @brief Remove all particles from the cell system.
   *
   * This allows linear time removal of all particles from
   * the system, removing each particle individually would
   * be quadratic.
   */
  void remove_all_particles();

  /**
   * @brief Get the underlying particle decomposition.
   *
   * Should be used solely for informative purposes.
   *
   * @return The active particle decomposition.
   */
  ParticleDecomposition const &decomposition() const {
    return assert(m_decomposition), *m_decomposition;
  }

private:
  ParticleDecomposition &decomposition() {
    return assert(m_decomposition), *m_decomposition;
  }

public:
  /**
   * @brief Increase the local resort level at least to @p level.
   */
  void set_resort_particles(Cells::Resort level) {
    m_resort_particles |= level;
    assert(m_resort_particles >= level);
  }

  /**
   * @brief Get the currently scheduled resort level.
   */
  unsigned get_resort_particles() const { return m_resort_particles; }

  /**
   * @brief Set the resort level to sorted.
   */
  void clear_resort_particles() { m_resort_particles = Cells::RESORT_NONE; }

  /**
   * @brief Check whether a particle has moved further than half the skin
   * since the last Verlet list update, thus requiring a resort.
   * @param additional_offset   Offset which is added to the distance the
   *                            particle has travelled when comparing to half
   *                            the Verlet skin (e.g., for Lees-Edwards BC).
   * @return Whether a resort is needed.
   */
  bool
  check_resort_required(Utils::Vector3d const &additional_offset = {}) const;

  auto get_le_pos_offset_at_last_resort() const {
    return m_le_pos_offset_at_last_resort;
  }

  /**
   * @brief Synchronize number of ghosts.
   */
  void ghosts_count();

  /**
   * @brief Update ghost particles.
   *
   * Update ghost particles with data from the real particles.
   *
   * @param data_parts Particle parts to update, combination of @ref
   * Cells::DataPart
   */
  void ghosts_update(unsigned data_parts);

  /**
   * @brief Update ghost particles, with particle resort if needed.
   *
   * Update ghost particles with data from the real particles.
   * Resort particles if a resort is due.
   *
   * @param data_parts Particle parts to update, combination of @ref
   * Cells::DataPart
   */
  void update_ghosts_and_resort_particle(unsigned data_parts);

  /**
   * @brief Add forces and torques from ghost particles to real particles.
   */
  void ghosts_reduce_forces();

  /**
   * @brief Begin the split-phase ghost force reduction (non-blocking).
   *
   * Posts all MPI sends/receives for the force reduction and returns
   * immediately.  The caller must later call @ref ghosts_reduce_forces_finish.
   * Asserts that no reduction is already in flight.
   *
   * Only meaningful when @c comm_cart.size() > 1.  At one rank the blocking
   * @ref ghosts_reduce_forces must be used instead (the reduction is then a
   * pure local copy with nothing to hide).
   */
  void ghosts_reduce_forces_start();

  /**
   * @brief Complete the split-phase ghost force reduction.
   *
   * Waits for all outstanding MPI requests and unpacks/reduces force data
   * into real particles.  Clears the pending state afterwards.
   *
   * Must be called exactly once after @ref ghosts_reduce_forces_start.
   */
  void ghosts_reduce_forces_finish();

  /** @brief True when a split-phase force reduction is in flight. */
  bool has_pending_ghost_reduce() const {
    return m_pending_ghost_reduce.has_value();
  }

#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  /** Add dipole fields from ghost particles to real particles. */
  void ghosts_reduce_dipole_field();

  /** Set dipole fields on all ghosts to zero. */
  void ghosts_reset_dipole_fields() {
    for_each_ghost_particle([](Particle &p) { p.dip_fld() = {}; });
  }
#endif

  /** Set forces and torques on all ghosts to zero. */
  void ghosts_reset_forces() {
    for_each_ghost_particle([](Particle &p) { p.force_and_torque() = {}; });
  }

#ifdef ESPRESSO_BOND_CONSTRAINT
  /**
   * @brief Add rattle corrections from ghost particles to real particles.
   */
  void ghosts_reduce_rattle_correction();
#endif

  /**
   * @brief Resort particles.
   */
  void resort_particles(bool global_flag);

  /** @brief Whether the Verlet skin is set. */
  auto is_verlet_skin_set() const { return m_verlet_skin_set; }

  /** @brief Get the Verlet skin. */
  auto get_verlet_skin() const { return m_verlet_skin; }

  /** @brief Set the Verlet skin. */
  void set_verlet_skin(double value);

  /** @brief Set the Verlet skin using a heuristic. */
  void set_verlet_skin_heuristic();

  void update_verlet_stats(int n_steps, int n_verlet_updates) {
    if (n_verlet_updates > 0) {
      m_verlet_reuse = n_steps / static_cast<double>(n_verlet_updates);
    } else {
      m_verlet_reuse = 0.;
    }
  }

  /** @brief Average number of integration steps the Verlet list was re-used */
  auto get_verlet_reuse() const { return m_verlet_reuse; }

  /**
   * @brief Resolve ids to particles.
   *
   * @param partner_ids Ids to resolve.
   * @return Vector of Particle pointers, or nothing if one of the ids was
   *         not found on this MPI rank.
   */
  auto resolve_bond_partners(std::span<const int> partner_ids) {
    using Partners =
        boost::container::static_vector<Particle *, max_bond_particles>;
    Partners partners;
    get_local_particles(partner_ids, std::back_inserter(partners));

    /* Check if id resolution failed for any partner */
    if (std::ranges::find(partners, nullptr) != partners.end()) {
      return std::optional<Partners>{};
    }

    return std::optional<Partners>{std::move(partners)};
  }

private:
  /**
   * @brief Execute kernel for every bond owned by a particle, reading the
   * bonds from the bond table.
   * @tparam Handler Callable, which can be invoked with
   *                 (Particle, int, std::span<Particle *>),
   *                 returning a bool.
   * @param p Particles for whom the bonds are evaluated.
   * @param handler is called for every bond, and handed
   *                p, the bond id and a span with the bond
   *                partners as arguments. Its return value
   *                should indicate if the bond was broken.
   */
  void handle_owned_bonds(Particle &p, auto const &handler) {
    // Owned bonds only: they carry the partner order the bond was created
    // with (e.g. the vertex-first order angle bonds rely on), and every
    // bond is processed exactly once.
    for (auto const bond : m_bond_table.owned(p.id())) {
      auto const partner_ids = bond.partner_ids();
      if (partner_ids.empty()) {
        continue; // bonds without partners are not evaluated
      }
      auto partners = resolve_bond_partners(partner_ids);
      if (not partners) {
        bond_resolution_error(partner_ids);
        continue;
      }
      auto const partners_span = std::span(partners->data(), partners->size());
      auto const bond_broken = handler(p, bond.bond_id(), partners_span);
      if (bond_broken) {
        bond_broken_error(p.id(), partner_ids);
      }
    }
  }

  /**
   * @brief Execute kernel for every bond of a flat bond list.
   * @param bonds    One of the bond lists of @ref LocalBondState, holding
   *                 one row of indices into the unique particles per bond.
   * @param handler  See @c handle_owned_bonds().
   */
  template <std::size_t N>
  void handle_bond_list(LocalBondList<N> const &bonds, auto const &handler) {
    constexpr auto n_partners = N - 1u;
    for (int i = 0; i < bonds.count; ++i) {
      std::array<Particle *, n_partners> partners;
      for (std::size_t j = 0u; j < n_partners; ++j) {
        partners[j] = m_unique_particles[bonds.list(i, j + 1u)];
      }
      auto &p = *m_unique_particles[bonds.list(i, 0)];
      auto const bond_broken =
          handler(p, bonds.bond_ids(i), std::span<Particle *>(partners));
      if (bond_broken) {
        std::array<int, n_partners> partner_ids;
        std::ranges::transform(partners, partner_ids.begin(),
                               [](Particle const *q) { return q->id(); });
        bond_broken_error(p.id(), partner_ids);
      }
    }
  }

  /**
   * @brief Go through ghost cells and remove the ghost entries from the
   * local particle index.
   */
  void invalidate_ghosts() {
    for (auto const &p : ghost_particles()) {
      if (get_local_particle(p.id()) == &p) {
        update_particle_index(p.id(), nullptr);
      }
    }
  }

  /** @brief Set the particle decomposition, keeping the particles. */
  void set_particle_decomposition(
      std::unique_ptr<ParticleDecomposition> &&decomposition) {
    assert(not m_pending_ghost_reduce.has_value() &&
           "set_particle_decomposition: ghost force reduction is still in "
           "flight — call ghosts_reduce_forces_finish() first");
    clear_particle_index();

    /* Swap in new cell system */
    std::swap(m_decomposition, decomposition);

    /* Add particles to new system */
    for (auto &p : Cells::particles(decomposition->local_cells())) {
      add_particle(std::move(p));
    }
  }

public:
  /**
   * @brief Set the particle decomposition to @ref AtomDecomposition.
   */
  void set_atom_decomposition();

  /**
   * @brief Set the particle decomposition to @ref RegularDecomposition.
   *
   * @param range Interaction range.
   * @param fully_connected_boundary neighbor cell directions for Lees-Edwards.
   */
  void set_regular_decomposition(
      double range,
      std::optional<std::pair<int, int>> fully_connected_boundary);

  /**
   * @brief Set the particle decomposition to @ref HybridDecomposition.
   *
   * @param cutoff_regular Interaction cutoff_regular.
   * @param n_square_types Particle types to put into n_square decomposition.
   */
  void set_hybrid_decomposition(double cutoff_regular,
                                std::set<int> n_square_types);

private:
  /**
   * @brief Run link_cell algorithm for local cells.
   *
   * @tparam Kernel Needs to be callable with (Particle, Particle, Distance).
   * @param kernel Pair kernel functor.
   */
  void link_cell(auto kernel) {
    auto const maybe_box = decomposition().minimum_image_distance();
    auto const local_cells_span = decomposition().local_cells();
    auto const first = boost::make_indirect_iterator(local_cells_span.begin());
    auto const last = boost::make_indirect_iterator(local_cells_span.end());

    if (maybe_box) {
      Algorithm::link_cell(
          first, last,
          [&kernel, df = detail::MinimalImageDistance{decomposition().box()}](
              Particle &p1, Particle &p2) { kernel(p1, p2, df(p1, p2)); });
    } else {
      if (decomposition().box().type() != BoxType::CUBOID) {
        throw std::runtime_error("Non-cuboid box type is not compatible with a "
                                 "particle decomposition that relies on "
                                 "EuclideanDistance for distance calculation.");
      }
      Algorithm::link_cell(
          first, last,
          [&kernel, df = detail::EuclidianDistance{}](
              Particle &p1, Particle &p2) { kernel(p1, p2, df(p1, p2)); });
    }
  }

public:
  auto get_max_id() const { return m_max_id; }

  void set_kokkos_handle(std::shared_ptr<KokkosHandle> handle);
  void rebuild_local_properties(double pair_cutoff);
  void reset_local_properties();
  /** @brief Zero the local force view. Its scatter replicas are zero. */
  void reset_local_force_buffers();
  /**
   * @brief Add the scatter replicas to the local force view and zero them.
   * Every force calculation that scatters forces ends with this reduction.
   */
  void contribute_and_reset_force_replicas();

  auto &get_id_to_index() { return *m_id_to_index; }
  auto &get_local_force() { return *m_local_force; }
  auto get_scatter_force() { return *m_scatter_force; }
#ifdef ESPRESSO_ROTATION
  auto &get_local_torque() { return *m_local_torque; }
  auto get_scatter_torque() { return *m_scatter_torque; }
  /** @brief Declare that a kernel scattering into the torque view is about
   *  to run. Must be called before the torque replicas are reduced via the
   *  force loop dispatch.
   */
  void mark_torque_replicas_dirty() { m_torque_replicas_dirty = true; }
  auto torque_replicas_dirty() const { return m_torque_replicas_dirty; }
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  auto &get_local_dip_fld() { return *m_local_dip_fld; }
  auto get_scatter_dip_fld() { return *m_scatter_dip_fld; }
  void mark_dip_fld_replicas_dirty() { m_dip_fld_replicas_dirty = true; }
  auto dip_fld_replicas_dirty() const { return m_dip_fld_replicas_dirty; }
#endif
#ifdef ESPRESSO_NPT
  auto &get_local_virial() { return *m_local_virial; }
  auto get_scatter_virial() { return *m_scatter_virial; }
  void mark_virial_replicas_dirty() { m_virial_replicas_dirty = true; }
  auto virial_replicas_dirty() const { return m_virial_replicas_dirty; }
#endif

  auto &get_aosoa() { return *m_aosoa; }
  auto const &get_aosoa() const { return *m_aosoa; }
  auto const &get_unique_particles() const { return m_unique_particles; }
  auto const &get_verlet_list_cabana() const { return *m_verlet_list_cabana; }
  auto &bond_state() { return *m_bond_state; }
  auto const &bond_state() const { return *m_bond_state; }
  /** @brief Free all local properties (Kokkos buffers and bond lists). */
  void clear_local_properties();
  /**
   * @brief Request a full rebuild of the local properties at the next force
   * calculation, but keep their buffers allocated.
   * The rebuild reuses buffers whose extents are unchanged and reallocates
   * the others, so this is enough after a change of particle data or bonds.
   * Freeing the buffers instead would make the rebuild allocate and
   * zero-fill the per-thread ScatterView replicas, O(n_threads * N), and
   * fault in fresh pages for every Cabana view.
   */
  void invalidate_local_properties();
  void reset_local_bond_lists();

  /** @brief Whether the local properties must be rebuilt, see
   *  @c m_local_properties_stale. */
  [[nodiscard]] auto are_local_properties_stale() const {
    return m_local_properties_stale;
  }

  /**
   * @brief Build the flat bond lists, see @ref LocalBondState::build().
   * Requires the index of every unique particle (@ref get_id_to_index()).
   */
  void build_local_bond_lists();

  /** @brief Every bond with at least one participant on this rank. */
  BondTable &bond_table() { return m_bond_table; }
  BondTable const &bond_table() const { return m_bond_table; }

  /**
   * @brief Request a rebuild if the Cabana Verlet list is empty.
   * Call this before @ref prepare_verlet_list_cabana when the force
   * calculation reads the list. The list stays empty after a rebuild that
   * skipped filling it, e.g. during steepest descent.
   */
  void require_verlet_list_cabana() {
    if (not m_verlet_list_cabana_filled) {
      m_local_properties_stale = true;
    }
  }

  /**
   * @brief Reset local properties of the Verlet list.
   * @param cutoff    Pair interaction cutoff.
   * @return True if a rebuild is needed.
   */
  [[nodiscard]] auto prepare_verlet_list_cabana(double cutoff) {
    auto const rebuild = are_local_properties_stale();
    if (rebuild) {
      // If we have to rebuild, we need to count the particles
      set_index_map(); // parallelized index_map
      // Create essential variables for MD
      rebuild_local_properties(cutoff);
    } else {
      // If we do not rebuild we can use the saved map
      reset_local_properties();
    }
    return rebuild;
  }

  void rebuild_verlet_list_cabana(auto &&kernel, bool rebuild_verlet_list) {
    assert(are_local_properties_stale());
    if (rebuild_verlet_list) {
      kernel(m_decomposition->local_cells(), m_decomposition->box(),
             *m_verlet_list_cabana);
    }
    // The kernel disables the Verlet list on overflow.
    m_verlet_list_cabana_filled = rebuild_verlet_list and use_verlet_list;
    m_local_properties_stale = false;
  }

  void set_index_map();

  inline void cell_list_loop(auto &&kernel) {
    kernel(m_decomposition->local_cells(), m_decomposition->box());
  }

private:
  /** @brief Zero the torque buffers iff a kernel scattered into them since
   *  the last reset (no-op otherwise, and without the ROTATION feature).
   */
  void reset_torque_replicas_if_dirty();
  /** @brief Same contract for the dipolar fields buffers. */
  void reset_dip_fld_replicas_if_dirty();
  /** @brief Same contract for the virial buffers (NPT feature). */
  void reset_virial_replicas_if_dirty();

  /** Non-bonded pair loop with verlet lists.
   *
   * @param pair_kernel Kernel to apply
   * @param verlet_criterion Filter for verlet lists.
   */
  template <class PairKernel, class VerletCriterion>
  void verlet_list_loop(PairKernel pair_kernel,
                        const VerletCriterion &verlet_criterion) {
    /* In this case the verlet list update is attached to
     * the pair kernel, and the verlet list is rebuilt as
     * we go. */
    if (m_rebuild_verlet_list) {
      m_verlet_list.clear();

      link_cell([&](Particle &p1, Particle &p2, Distance const &d) {
        if (verlet_criterion(p1, p2, d.dist2)) {
          m_verlet_list.emplace_back(&p1, &p2);
          pair_kernel(p1, p2, d);
        }
      });

      m_rebuild_verlet_list = false;
      m_local_properties_stale = true;
    } else {
      auto const maybe_box = decomposition().minimum_image_distance();
      /* In this case the pair kernel is just run over the verlet list. */
      if (maybe_box) {
        auto const distance_function =
            detail::MinimalImageDistance{decomposition().box()};
        for (auto const &[p1, p2] : m_verlet_list) {
          pair_kernel(*p1, *p2, distance_function(*p1, *p2));
        }
      } else {
        auto const distance_function = detail::EuclidianDistance{};
        for (auto const &[p1, p2] : m_verlet_list) {
          pair_kernel(*p1, *p2, distance_function(*p1, *p2));
        }
      }
    }
  }

public:
  /**
   * @brief Whether the flat bond lists of @ref LocalBondState can be used.
   *
   * They are built together with the Verlet list during the short-range
   * calculation, and become stale as soon as particles are resorted or
   * @ref System::System::on_particle_change() is triggered, e.g. by a
   * change of the bond topology.
   */
  [[nodiscard]] bool are_local_bond_lists_valid() const {
    return m_bond_state and not m_local_properties_stale;
  }

  /** Bonded loop.
   *
   * Visits every bond with one to three partners exactly once, on the MPI
   * rank that owns its first particle. The bonds are read from the flat
   * bond lists when these are valid, and from the bond table otherwise;
   * the order in which bonds are visited is unspecified.
   *
   * @param bond_kernel Kernel to apply, invoked with
   *                    (Particle &, int, std::span<Particle *>), i.e. the
   *                    first particle, the bond id and the bond partners.
   *                    Its return value indicates if the bond was broken.
   */
  template <class BondKernel> void bond_loop(BondKernel const &bond_kernel) {
    if (are_local_bond_lists_valid()) {
      auto const &bs = *m_bond_state;
      handle_bond_list(bs.pairs, bond_kernel);
      handle_bond_list(bs.angles, bond_kernel);
      handle_bond_list(bs.dihedrals, bond_kernel);
    } else {
      for (auto &p : local_particles()) {
        handle_owned_bonds(p, bond_kernel);
      }
    }
  }

  /** Non-bonded pair loop.
   * @param pair_kernel Kernel to apply
   */
  template <class PairKernel> void non_bonded_loop(PairKernel pair_kernel) {
    link_cell(pair_kernel);
  }

  /** Non-bonded pair loop with potential use
   * of verlet lists.
   * @param pair_kernel Kernel to apply
   * @param verlet_criterion Filter for verlet lists.
   */
  template <class PairKernel, class VerletCriterion>
  void non_bonded_loop(PairKernel pair_kernel,
                       const VerletCriterion &verlet_criterion) {
    if (use_verlet_list) {
      verlet_list_loop(pair_kernel, verlet_criterion);
    } else {
      /* No verlet lists, just run the kernel with pairs from the cells. */
      link_cell(pair_kernel);
    }
  }

  /**
   * @brief Check that particle index is commensurate with particles.
   *
   * For each local particles is checked that has a correct entry
   * in the particles index, and that there are no excess (non-existing)
   * particles in the index.
   */
  void check_particle_index() const;

  /**
   * @brief Check that particles are in the correct cell.
   *
   * This checks for all local particles that the result
   * of particles_to_cell is the cell the particles is
   * actually in, e.g. that the particles are sorted according
   * to particles_to_cell.
   */
  void check_particle_sorting() const;

public:
  /**
   * @brief Find cell a particle is stored in.
   *
   * For local particles, this returns the cell they
   * are stored in, otherwise nullptr is returned.
   *
   * @param p Particle to find cell for
   * @return Cell for particle or nullptr.
   */
  Cell *find_current_cell(const Particle &p) {
    assert(not get_resort_particles());

    if (p.is_ghost()) {
      return nullptr;
    }

    return particle_to_cell(p);
  }

  /**
   * @brief Run kernel on all particles inside local cell and its neighbors.
   *
   * @param p      Particle to find cell for
   * @param kernel Function with signature <tt>double(Particle const&,
   *               Particle const&, Utils::Vector3d const&)</tt>
   * @return false if cell is not found, otherwise true
   */
  template <class Kernel>
  bool run_on_particle_short_range_neighbors(Particle const &p,
                                             Kernel &kernel) {
    auto const cell = find_current_cell(p);

    if (cell == nullptr) {
      return false;
    }

    auto const maybe_box = decomposition().minimum_image_distance();

    if (maybe_box) {
      auto const distance_function =
          detail::MinimalImageDistance{decomposition().box()};
      short_range_neighbor_loop(p, cell, kernel, distance_function);
    } else {
      auto const distance_function = detail::EuclidianDistance{};
      short_range_neighbor_loop(p, cell, kernel, distance_function);
    }
    return true;
  }

private:
  template <class Kernel, class DistanceFunc>
  void short_range_neighbor_loop(Particle const &p1, Cell *const cell,
                                 Kernel &kernel, DistanceFunc const &df) {
    /* Iterate over particles inside cell */
    for (auto const &p2 : cell->particles()) {
      if (p1.id() != p2.id()) {
        auto const vec = df(p1, p2).vec21;
        kernel(p1, p2, vec);
      }
    }
    /* Iterate over all neighbors */
    for (auto const neighbor : cell->neighbors().all()) {
      /* Iterate over particles in neighbors */
      if (neighbor != cell) {
        for (auto const &p2 : neighbor->particles()) {
          auto const vec = df(p1, p2).vec21;
          kernel(p1, p2, vec);
        }
      }
    }
  }
};
