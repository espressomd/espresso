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

#include "aosoa_pack.hpp"
#include "cell_system/LocalBondState.hpp"
#include "forces_inline.hpp"

#include <utils/Vector.hpp>

#include <Kokkos_Core.hpp>
#include <Kokkos_ScatterView.hpp>

#include <cstddef>
#include <optional>
#include <variant>

/**
 * @brief Number of bonds processed per parallel work item.
 *
 * Every bond kernel obtains its ScatterView accessors once per chunk instead
 * of once per bond: on the OpenMP backend `ScatterView::access()` queries the
 * hardware thread id, which is comparable in cost to a cheap bond force.
 */
inline constexpr std::size_t bond_kernel_chunk_size = 128;

/** @brief Number of chunks needed to cover @p n_bonds bonds. */
constexpr std::size_t bond_kernel_n_chunks(std::size_t n_bonds) {
  return (n_bonds + bond_kernel_chunk_size - 1) / bond_kernel_chunk_size;
}

/**
 * @brief Adapter running a bond kernel over contiguous chunks of bonds.
 *
 * If the wrapped kernel provides `run_range(begin, end)`, it is used to
 * process bonds `[begin, end)` with one set of ScatterView accessors;
 * otherwise the kernel's per-bond `operator()` is called for each bond.
 */
template <class Kernel> struct ChunkedBondsKernel {
  Kernel kernel;
  std::size_t n_bonds;

  ESPRESSO_ATTR_ALWAYS_INLINE inline void
  operator()(std::size_t const chunk) const {
    auto const begin = chunk * bond_kernel_chunk_size;
    auto const end = Kokkos::min(begin + bond_kernel_chunk_size, n_bonds);
    if constexpr (requires { kernel.run_range(begin, end); }) {
      kernel.run_range(begin, end);
    } else {
      for (auto idx = begin; idx < end; ++idx) {
        kernel(idx);
      }
    }
  }
};

struct BondsKernelData {
  BondedInteractionsMap const &bonded_ias;
  BondBreakage::BondBreakage &bond_breakage;
  BoxGeometry const &box_geo;
  CellStructure::ScatterForce local_force;
#ifdef ESPRESSO_NPT
  CellStructure::ScatterVirial local_virial;
  /** @brief Whether the virial is needed, i.e. the NPT integrator runs. */
  bool compute_virial;
#endif
  CellStructure::AoSoA_pack const &aosoa;
  bool const has_breakage_specs;
};

struct PairBondsKernel {
  BondsKernelData data;
  LocalBondList<2>::ListType bond_list;
  LocalBondList<2>::IdsType bond_ids;
  Coulomb::ShortRangeForceKernel::kernel_type const *const coulomb_kernel;

  PairBondsKernel(
      BondsKernelData data_, LocalBondList<2>::ListType bond_list_,
      LocalBondList<2>::IdsType bond_ids_,
      Coulomb::ShortRangeForceKernel::kernel_type const *coulomb_kernel_)
      : data(std::move(data_)), bond_list(std::move(bond_list_)),
        bond_ids(std::move(bond_ids_)), coulomb_kernel(coulomb_kernel_) {}

  ESPRESSO_ATTR_ALWAYS_INLINE inline void operator()(std::size_t idx) const {
    run_range(idx, idx + 1);
  }

  /** @brief Process bonds `[begin, end)` with one set of accessors. */
  ESPRESSO_ATTR_ALWAYS_INLINE inline void run_range(std::size_t begin,
                                                    std::size_t end) const {
    auto local_force = data.local_force.access();
#ifdef ESPRESSO_NPT
    auto local_virial = data.local_virial.access();
#endif
    for (auto idx = begin; idx < end; ++idx) {
      compute(idx, local_force
#ifdef ESPRESSO_NPT
              ,
              local_virial
#endif
      );
    }
  }

  template <class ForceAccess
#ifdef ESPRESSO_NPT
            ,
            class VirialAccess
#endif
            >
  ESPRESSO_ATTR_ALWAYS_INLINE inline void compute(std::size_t idx,
                                                  ForceAccess &local_force
#ifdef ESPRESSO_NPT
                                                  ,
                                                  VirialAccess &local_virial
#endif
  ) const {
    auto const &bonded_ias = data.bonded_ias;
    auto const &box_geo = data.box_geo;
    auto const &aosoa = data.aosoa;
    auto &bond_breakage = data.bond_breakage;
    auto const has_breakage_specs = data.has_breakage_specs;
    auto const bond_id = bond_ids(idx);

    auto const i = bond_list(idx, 0);
    auto const j = bond_list(idx, 1);
    auto const &iaparams = bonded_ias.params(bond_id);

    auto const dx =
        box_geo.get_mi_vector(aosoa.get_vector_at(aosoa.position, i),
                              aosoa.get_vector_at(aosoa.position, j));
    //  Consider for bond breakage
    if (has_breakage_specs &&
        bond_breakage.check_and_handle_breakage(
            aosoa.id(i), {{aosoa.id(j), std::nullopt}}, bond_id, dx.norm())) {
      return;
    }

    if (auto const *iap = std::get_if<ThermalizedBond>(&iaparams)) {
      auto const result = iap->forces(
#ifdef ESPRESSO_MASS
          aosoa.mass(i), aosoa.mass(j),
#else
          1.0, 1.0,
#endif
          aosoa.get_vector_at(aosoa.velocity, i),
          aosoa.get_vector_at(aosoa.velocity, j), aosoa.id(i), aosoa.id(j), dx);
      if (result) {
        auto const &forces = result.value();

        local_force(i, 0) += std::get<0>(forces)[0];
        local_force(i, 1) += std::get<0>(forces)[1];
        local_force(i, 2) += std::get<0>(forces)[2];
        local_force(j, 0) += std::get<1>(forces)[0];
        local_force(j, 1) += std::get<1>(forces)[1];
        local_force(j, 2) += std::get<1>(forces)[2];
      } else {
        auto partner_id = aosoa.id(j);
        bond_broken_error(aosoa.id(i), {&partner_id, 1});
      }
      return;
    }

    auto const result =
        calc_bond_pair_force(iaparams, dx,
#ifdef ESPRESSO_ELECTROSTATICS
                             aosoa.charge(i) * aosoa.charge(j), coulomb_kernel
#else
                             0.0, nullptr
#endif
        );

    if (result) {
      auto const f = result.value();
      local_force(i, 0) += f[0];
      local_force(i, 1) += f[1];
      local_force(i, 2) += f[2];
      local_force(j, 0) -= f[0];
      local_force(j, 1) -= f[1];
      local_force(j, 2) -= f[2];
#ifdef ESPRESSO_NPT
      if (data.compute_virial) {
        auto const virial = hadamard_product(f, dx);
        local_virial(0) += virial[0];
        local_virial(1) += virial[1];
        local_virial(2) += virial[2];
      }
#endif
    } else {
      auto partner_id = aosoa.id(j);
      bond_broken_error(aosoa.id(i), {&partner_id, 1});
    }
  }
};

struct AngleBondsKernel {
  BondsKernelData data;
  LocalBondList<3>::ListType bond_list;
  LocalBondList<3>::IdsType bond_ids;

  AngleBondsKernel(BondsKernelData data_, LocalBondList<3>::ListType bond_list_,
                   LocalBondList<3>::IdsType bond_ids_)
      : data(std::move(data_)), bond_list(std::move(bond_list_)),
        bond_ids(std::move(bond_ids_)) {}

  ESPRESSO_ATTR_ALWAYS_INLINE inline void operator()(std::size_t idx) const {
    run_range(idx, idx + 1);
  }

  /** @brief Process bonds `[begin, end)` with one force accessor. */
  ESPRESSO_ATTR_ALWAYS_INLINE inline void run_range(std::size_t begin,
                                                    std::size_t end) const {
    auto local_force = data.local_force.access();
    for (auto idx = begin; idx < end; ++idx) {
      compute(idx, local_force);
    }
  }

  template <class ForceAccess>
  ESPRESSO_ATTR_ALWAYS_INLINE inline void
  compute(std::size_t idx, ForceAccess &local_force) const {
    auto const &bonded_ias = data.bonded_ias;
    auto const &box_geo = data.box_geo;
    auto const &aosoa = data.aosoa;
    auto &bond_breakage = data.bond_breakage;
    auto const has_breakage_specs = data.has_breakage_specs;
    auto const bond_id = bond_ids(idx);

    auto const i = bond_list(idx, 0);
    auto const j = bond_list(idx, 1);
    auto const k = bond_list(idx, 2);
    auto const &iaparams = bonded_ias.params(bond_id);

    auto const pos1 = aosoa.get_vector_at(aosoa.position, i);
    auto const pos2 = aosoa.get_vector_at(aosoa.position, j);
    auto const pos3 = aosoa.get_vector_at(aosoa.position, k);
    auto const vec1 = box_geo.get_mi_vector(pos2, pos1);
    auto const vec2 = box_geo.get_mi_vector(pos3, pos1);

    //  Consider for bond breakage
    if (has_breakage_specs &&
        bond_breakage.check_and_handle_breakage(
            aosoa.id(i), {{aosoa.id(j), aosoa.id(k)}}, bond_id,
            box_geo.get_mi_vector(pos2, pos3).norm())) {
      return;
    }
    if (std::get_if<OifGlobalForcesBond>(&iaparams)) {
      return;
    }

    auto const result = calc_bonded_three_body_force(iaparams, vec1, vec2);

    if (result) {
      auto const &forces = result.value();

      local_force(i, 0) += std::get<0>(forces)[0];
      local_force(i, 1) += std::get<0>(forces)[1];
      local_force(i, 2) += std::get<0>(forces)[2];
      local_force(j, 0) += std::get<1>(forces)[0];
      local_force(j, 1) += std::get<1>(forces)[1];
      local_force(j, 2) += std::get<1>(forces)[2];
      local_force(k, 0) += std::get<2>(forces)[0];
      local_force(k, 1) += std::get<2>(forces)[1];
      local_force(k, 2) += std::get<2>(forces)[2];
    } else {
      std::array<int, 2> pids = {aosoa.id(j), aosoa.id(k)};
      bond_broken_error(aosoa.id(i), {pids.data(), 2});
    }
  }
};

struct DihedralBondsKernel {
  BondsKernelData data;
  LocalBondList<4>::ListType bond_list;
  LocalBondList<4>::IdsType bond_ids;

  DihedralBondsKernel(BondsKernelData data_,
                      LocalBondList<4>::ListType bond_list_,
                      LocalBondList<4>::IdsType bond_ids_)
      : data(std::move(data_)), bond_list(std::move(bond_list_)),
        bond_ids(std::move(bond_ids_)) {}

  ESPRESSO_ATTR_ALWAYS_INLINE inline void operator()(std::size_t idx) const {
    run_range(idx, idx + 1);
  }

  /** @brief Process bonds `[begin, end)` with one force accessor. */
  ESPRESSO_ATTR_ALWAYS_INLINE inline void run_range(std::size_t begin,
                                                    std::size_t end) const {
    auto local_force = data.local_force.access();
    for (auto idx = begin; idx < end; ++idx) {
      compute(idx, local_force);
    }
  }

  template <class ForceAccess>
  ESPRESSO_ATTR_ALWAYS_INLINE inline void
  compute(std::size_t idx, ForceAccess &local_force) const {
    auto const &bonded_ias = data.bonded_ias;
    auto const &box_geo = data.box_geo;
    auto const &aosoa = data.aosoa;
    auto const bond_id = bond_ids(idx);

    auto const i = bond_list(idx, 0);
    auto const j = bond_list(idx, 1);
    auto const k = bond_list(idx, 2);
    auto const m = bond_list(idx, 3);
    auto const &iaparams = bonded_ias.params(bond_id);

    auto const pos1 = aosoa.get_vector_at(aosoa.position, i);
    auto const pos2 = aosoa.get_vector_at(aosoa.position, j);
    auto const pos3 = aosoa.get_vector_at(aosoa.position, k);
    auto const pos4 = aosoa.get_vector_at(aosoa.position, m);
    auto const vel1 = aosoa.get_vector_at(aosoa.velocity, i);
    auto const vel3 = aosoa.get_vector_at(aosoa.velocity, k);
    auto const image1 = aosoa.get_vector_at(aosoa.image, i);

    auto const result = calc_bonded_four_body_force(
        iaparams, box_geo, pos1, pos2, pos3, pos4, vel1, vel3, image1);

    if (result) {
      auto const &forces = result.value();

      local_force(i, 0) += std::get<0>(forces)[0];
      local_force(i, 1) += std::get<0>(forces)[1];
      local_force(i, 2) += std::get<0>(forces)[2];
      local_force(j, 0) += std::get<1>(forces)[0];
      local_force(j, 1) += std::get<1>(forces)[1];
      local_force(j, 2) += std::get<1>(forces)[2];
      local_force(k, 0) += std::get<2>(forces)[0];
      local_force(k, 1) += std::get<2>(forces)[1];
      local_force(k, 2) += std::get<2>(forces)[2];
      local_force(m, 0) += std::get<3>(forces)[0];
      local_force(m, 1) += std::get<3>(forces)[1];
      local_force(m, 2) += std::get<3>(forces)[2];
    } else {
      std::array<int, 3> pids = {aosoa.id(j), aosoa.id(k), aosoa.id(m)};
      bond_broken_error(aosoa.id(i), {pids.data(), 3});
    }
  }
};
