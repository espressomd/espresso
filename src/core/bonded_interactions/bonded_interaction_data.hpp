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

#pragma once

/** @file
 *  Data structures for bonded interactions.
 *  For more information on how to add new interactions, see @ref bondedIA_new.
 */

#include <config/config.hpp>

#include "angle_cosine.hpp"
#include "angle_cossquare.hpp"
#include "angle_harmonic.hpp"
#include "bonded_coulomb.hpp"
#include "bonded_coulomb_sr.hpp"
#include "bonded_tab.hpp"
#include "dihedral.hpp"
#include "fene.hpp"
#include "harmonic.hpp"
#include "immersed_boundary/ibm_tribend.hpp"
#include "immersed_boundary/ibm_triel.hpp"
#include "immersed_boundary/ibm_volcons.hpp"
#include "object-in-fluid/oif_global_forces_params.hpp"
#include "object-in-fluid/oif_local_forces.hpp"
#include "quartic.hpp"
#include "rigid_bond.hpp"
#include "thermalized_bond.hpp"

#include "Particle.hpp"
#include "bond_queries.hpp"
#include "system/Leaf.hpp"

#include <utils/Vector.hpp>
#include <utils/device_qualifier.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <memory>
#include <optional>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

/** Interaction type for unused bonded interaction slots */
struct NoneBond { // LCOV_EXCL_LINE
  static constexpr int num = 0;
  double cutoff() const { return bonded_inactive_cutoff; }
};

/** Interaction type for virtual bonds */
struct VirtualBond { // LCOV_EXCL_LINE
  static constexpr int num = 1;
  double cutoff() const { return bonded_inactive_cutoff; }
};

/** Variant in which to store the parameters of an individual bonded
 *  interaction
 */
using Bonded_IA_Parameters =
    std::variant<NoneBond, FeneBond, HarmonicBond, QuarticBond, BondedCoulomb,
                 BondedCoulombSR, AngleHarmonicBond, AngleCosineBond,
                 AngleCossquareBond, DihedralBond, TabulatedDistanceBond,
                 TabulatedAngleBond, TabulatedDihedralBond, ThermalizedBond,
                 RigidBond, IBMTriel, IBMVolCons, IBMTribend,
                 OifGlobalForcesBond, OifLocalForcesBond, VirtualBond>;

/**
 * @brief container for bonded interactions.
 */
class BondedInteractionsMap : public System::Leaf<BondedInteractionsMap> {
  using container_type =
      std::unordered_map<int, std::shared_ptr<Bonded_IA_Parameters>>;

  /**
   * @brief Bonds of the local particles of the system this container is
   * bound to. Cached by @ref set_bond_table(), since
   * @ref pair_bond_exists_between() is called from pair kernels, where
   * locking the system is too costly.
   */
  BondTable const *m_bond_table = nullptr;

public:
  using key_type = container_type::key_type;
  using mapped_type = container_type::mapped_type;
  using value_type = container_type::value_type;
  using iterator = container_type::iterator;
  using const_iterator = container_type::const_iterator;

  BondedInteractionsMap() = default;
  virtual ~BondedInteractionsMap() = default;

  iterator begin() { return m_params.begin(); }
  iterator end() { return m_params.end(); }
  const_iterator begin() const { return m_params.begin(); }
  const_iterator end() const { return m_params.end(); }

  void insert(key_type const &key, mapped_type const &ptr) {
    if (m_params.contains(key)) {
      deactivate_bond(m_params.at(key));
    }
    activate_bond(ptr);
    next_key = std::max(next_key, key + 1);
    m_params[key] = ptr;
    on_ia_change();
  }
  key_type insert(mapped_type const &ptr) {
    activate_bond(ptr);
    auto const key = next_key++;
    m_params[key] = ptr;
    on_ia_change();
    return key;
  }
  auto erase(key_type const &key) {
    if (m_params.contains(key)) {
      deactivate_bond(m_params.at(key));
    }
    auto &&obj = m_params.erase(key);
    on_ia_change();
    return obj;
  }
  virtual void activate_bond(mapped_type const &ptr);
  virtual void deactivate_bond(mapped_type const &ptr);
  mapped_type const &at(key_type const &key) const { return m_params.at(key); }
  /**
   * @brief Parameters of a bonded interaction, for the bond kernels.
   * Unlike @ref at(), the lookup is a plain array access, but the key
   * must exist.
   */
  Bonded_IA_Parameters const &params(key_type key) const {
    assert(key >= 0 and static_cast<std::size_t>(key) < m_params_by_key.size());
    assert(m_params_by_key[static_cast<std::size_t>(key)] != nullptr);
    return *m_params_by_key[static_cast<std::size_t>(key)];
  }
  bool contains(key_type const &key) const { return m_params.contains(key); }
  bool empty() const { return m_params.empty(); }
  auto size() const { return m_params.size(); }
  DEVICE_QUALIFIER
  auto get_next_key() const { return next_key; }
  auto get_zero_based_type(int bond_id) const {
    return contains(bond_id) ? static_cast<int>(at(bond_id)->index()) : 0;
  }
  DEVICE_QUALIFIER
  auto get_n_thermalized_bonds() const {
    assert(n_thermalized_bonds >= 0);
    return n_thermalized_bonds;
  }
#ifdef ESPRESSO_BOND_CONSTRAINT
  DEVICE_QUALIFIER
  auto get_n_rigid_bonds() const {
    assert(n_rigid_bonds >= 0);
    return n_rigid_bonds;
  }
  /**
   * @brief Per-bond-type RATTLE constraint virial.
   *
   * Accumulated bond-by-bond inside @ref correct_position_shake() (indexed by
   * bond id, same convention as @ref Observable_stat::bonded_contribution()),
   * where the pairwise correction/mass/bond-vector are all unambiguous,
   * regardless of how many rigid bonds a particle participates in.
   * Reset at the start of every SHAKE call; consumed by
   * @ref System::System::calculate_pressure().
   */
  std::vector<Utils::Vector9d> rigid_bond_virial;
#endif // ESPRESSO_BOND_CONSTRAINT
  std::optional<key_type> find_bond_id(mapped_type const &target_bond) const {
    for (auto const &[bond_id, bond] : m_params) {
      if (bond == target_bond) {
        return bond_id;
      }
    }
    return std::nullopt;
  }

  /**
   * @brief Calculate the maximal cutoff of bonded interactions, required to
   * determine the cell size for communication.
   *
   * Bond angle and dihedral potentials do not contain a cutoff intrinsically.
   * The cutoff for these potentials depends on the bond length potentials
   * (it is assumed that particles participating in a bond angle or dihedral
   * potential are bound to each other by some bond length potential). For bond
   * angle potentials nothing has to be done. For dihedral potentials the cutoff
   * is set to twice the maximal cutoff because the particle in which the bond
   * is stored is only bonded to the first two partners, one of which has an
   * additional bond to the third partner.
   */
  double maximal_cutoff() const;

  /**
   * @brief Check whether a pair bond of a given type connects two particles.
   *
   * The bonds are read from the particle that is not a ghost.
   *
   * @param p1     first particle
   * @param p2     second particle
   * @tparam BondType Bond type to check for. Must be of one of the types in
   *                  @ref Bonded_IA_Parameters.
   */
  template <typename BondType>
  bool pair_bond_exists_between(Particle const &p1, Particle const &p2) const {
    if constexpr (std::is_same_v<BondType, ThermalizedBond>) {
      // skip the bond table lookup when no such bond can exist; the
      // counter is negative while it is being recomputed
      if (n_thermalized_bonds == 0) {
        return false;
      }
    }
    assert(m_bond_table);
    return ::pair_bond_exists(*m_bond_table, p1, p2, [this](int bond_id) {
      return std::holds_alternative<BondType>(params(bond_id));
    });
  }

  /**
   * @brief Set the bonds queried by @ref pair_bond_exists_between.
   * Must be called when attaching the container to a system.
   */
  void set_bond_table(BondTable const *bond_table) {
    m_bond_table = bond_table;
  }

  void on_ia_change();

private:
  container_type m_params = {};
  /** @brief Parameters indexed by key, see @ref params(). */
  std::vector<Bonded_IA_Parameters const *> m_params_by_key;
  key_type next_key = static_cast<key_type>(0);
  int n_thermalized_bonds = 0;
#ifdef ESPRESSO_BOND_CONSTRAINT
  int n_rigid_bonds = 0;
#endif
};

/** @brief Get the number of bonded partners for the specified bond. */
inline int number_of_partners(Bonded_IA_Parameters const &iaparams) {
  return std::visit([]<typename T>(T const &) { return T::num; }, iaparams);
}
