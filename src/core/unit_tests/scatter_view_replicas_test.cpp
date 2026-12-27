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

#define BOOST_TEST_MODULE "ScatterView replica reduction"
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "cell_system/CellStructure.hpp"
#include "kokkos_helpers.hpp"

#include <Kokkos_Core.hpp>
#include <Kokkos_ScatterView.hpp>

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

struct GlobalConfig {
  GlobalConfig() { Kokkos::initialize(); }
  ~GlobalConfig() { Kokkos::finalize(); }
};

BOOST_TEST_GLOBAL_CONFIGURATION(GlobalConfig);

using ForceType = CellStructure::ForceType;
using ScatterForce = CellStructure::ScatterForce;
using execution_space = CellStructure::execution_space;

/** Scatter integer-valued contributions from all threads. */
static void scatter(ScatterForce &scatter_view, std::size_t n) {
  Kokkos::parallel_for("scatter",
                       Kokkos::RangePolicy<execution_space>(0, 4 * n),
                       [=](std::size_t const k) {
                         auto access = scatter_view.access();
                         for (int d = 0; d < 3; ++d) {
                           access(k % n, d) += static_cast<double>(k % 7 + d);
                         }
                       });
  execution_space{}.fence();
}

/** @param in_place  Whether the destination is replica 0 of its ScatterView. */
static void check_contribute_and_zero_replicas(bool in_place) {
  // the reduction works on blocks of 512 values, i.e. 170.67 particles
  for (std::size_t const n : {1ul, 170ul, 171ul, 512ul, 4099ul}) {
    ForceType dest("dest", n);
    ForceType reference("reference", n);
    ScatterForce scatter_dest(dest);
    if (in_place) {
      dest = scatter_dest.subview();
    }
    ScatterForce scatter_reference(reference);
    auto const replicas = kokkos_scatter_view_replicas(scatter_dest);
#ifdef KOKKOS_ENABLE_OPENMP
    BOOST_REQUIRE_EQUAL(replicas.size(),
                        Kokkos::OpenMP().concurrency() * 3u * n);
#endif
    // second round: scatter into the replicas zeroed by the first round
    for (int round = 0; round < 2; ++round) {
      scatter(scatter_dest, n);
      scatter_reference.reset();
      scatter(scatter_reference, n);
      kokkos_contribute_and_zero_replicas(dest, scatter_dest);
      Kokkos::Experimental::contribute(reference, scatter_reference);
      BOOST_REQUIRE(std::ranges::all_of(
          replicas.subspan(in_place ? std::min(dest.size(), replicas.size())
                                    : 0u),
          [](double const value) { return value == 0.; }));
      for (std::size_t i = 0u; i < n; ++i) {
        for (int d = 0; d < 3; ++d) {
          BOOST_REQUIRE_EQUAL(dest(i, d), reference(i, d));
        }
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(contribute_and_zero_replicas) {
  check_contribute_and_zero_replicas(false);
  check_contribute_and_zero_replicas(true);
}

BOOST_AUTO_TEST_CASE(reduce_and_zero_replicas_partition_overwrite) {
  // partition sizes below, above and at multiples of the block of 512 values
  for (std::size_t const n_replicas : {1ul, 3ul}) {
    for (std::size_t const n : {1ul, 300ul, 1000ul, 2051ul}) {
      for (std::size_t const partition :
           {1ul, 7ul, 100ul, 512ul, 700ul, 1024ul, 5000ul}) {
        for (bool const overwrite : {false, true}) {
          std::vector<double> replicas(n_replicas * n);
          std::vector<double> dest(n);
          std::vector<double> reference(n);
          for (std::size_t i = 0u; i < n; ++i) {
            dest[i] = static_cast<double>(i % 11 + 1);
            reference[i] = overwrite ? 0. : dest[i];
          }
          for (std::size_t t = 0u; t < n_replicas; ++t) {
            for (std::size_t i = 0u; i < n; ++i) {
              auto const value = static_cast<double>((i + 3u * t) % 13);
              replicas[t * n + i] = value;
              reference[i] += value;
            }
          }
          kokkos_reduce_and_zero_replicas<execution_space>(
              std::span(replicas), std::span(dest), partition, overwrite);
          BOOST_REQUIRE(std::ranges::all_of(
              replicas, [](double const value) { return value == 0.; }));
          for (std::size_t i = 0u; i < n; ++i) {
            BOOST_REQUIRE_EQUAL(dest[i], reference[i]);
          }
        }
      }
    }
  }
}
