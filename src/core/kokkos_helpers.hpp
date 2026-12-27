/*
 * Copyright (C) 2025-2026 The ESPResSo project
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

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>
#include <type_traits>

#include <Kokkos_Core.hpp>
#include <Kokkos_ScatterView.hpp>

/**
 * @brief Wrapper for ``Kokkos::deep_copy`` that skips fork/join when
 * the number of threads is 1.
 */
ESPRESSO_ATTR_ALWAYS_INLINE inline void
kokkos_deep_copy(auto const &exec_space, auto const &view, auto const &value) {
  using View = std::remove_cvref_t<decltype(view)>;
  if constexpr (Kokkos::SpaceAccessibility<
                    Kokkos::DefaultHostExecutionSpace,
                    typename View::memory_space>::accessible) {
    if (Kokkos::num_threads() == 1 and view.span_is_contiguous()) {
      std::fill_n(view.data(), view.span(),
                  static_cast<typename View::value_type>(value));
      return;
    }
  }
  Kokkos::deep_copy(exec_space, view, value);
}

/**
 * @brief Wrapper for ``Kokkos::parallel_for`` that skips fork/join when
 * the number of threads is 1.
 */
template <class ExecutionSpace = Kokkos::DefaultHostExecutionSpace>
ESPRESSO_ATTR_ALWAYS_INLINE inline void
kokkos_parallel_range_for(auto const &name, auto start, auto end,
                          auto const &kernel) {
  if (Kokkos::num_threads() > 1) {
    Kokkos::RangePolicy<ExecutionSpace> policy(start, end);
    Kokkos::parallel_for(name, policy, kernel);
  } else {
    for (auto p_index = start; p_index < end; ++p_index) {
      kernel(p_index);
    }
  }
}

/**
 * @brief Per-thread replicas of a sum ScatterView, as one span.
 * A duplicated ScatterView stores one replica per value of the global
 * @c UniqueToken of its execution space, contiguously and starting with
 * replica 0 (@c subview()). A non-duplicated ScatterView has no replicas:
 * it scatters directly into its destination view.
 */
template <class DataType, class Device, class Duplication, class Contribution>
auto kokkos_scatter_view_replicas(
    Kokkos::Experimental::ScatterView<
        DataType, Kokkos::LayoutRight, Device, Kokkos::Experimental::ScatterSum,
        Duplication, Contribution> const &scatter_view) {
  auto const replica = scatter_view.subview();
  using value_type = typename decltype(replica)::non_const_value_type;
  if constexpr (std::is_same_v<Duplication,
                               Kokkos::Experimental::ScatterDuplicated>) {
    using execution_space = typename Device::execution_space;
    Kokkos::Experimental::UniqueToken<
        execution_space, Kokkos::Experimental::UniqueTokenScope::Global> const
        token;
    assert(replica.span_is_contiguous());
    return std::span<value_type>(replica.data(),
                                 static_cast<std::size_t>(token.size()) *
                                     replica.size());
  } else {
    return std::span<value_type>{};
  }
}

/**
 * @brief Add per-thread replicas to their destination and zero them.
 * The replicas are consecutive arrays of @c dest.size() values. The
 * summation order is the one of @c Kokkos::Experimental::contribute:
 * <tt>dest += replica_0; dest += replica_1; ...</tt>
 * With @p overwrite, the first replica replaces the content of @c dest:
 * <tt>dest = replica_0; dest += replica_1; ...</tt>
 *
 * The values are distributed over the threads in partitions of
 * @p partition consecutive values. Within a partition, blocks of 512
 * values are reduced replica by replica, so that only two contiguous
 * streams are accessed at a time. A loop over all replicas for every value
 * instead accesses one stream per replica; when
 * <tt>dest.size() * sizeof(T)</tt> is a multiple of the page size, all
 * streams map to the same L1 cache sets and their loads and stores 4K-alias.
 *
 * @param replicas   Per-thread replicas.
 * @param dest       Destination.
 * @param partition  Number of consecutive values per parallel work item.
 * @param overwrite  Overwrite @c dest instead of adding to it.
 */
template <class ExecutionSpace = Kokkos::DefaultHostExecutionSpace, typename T>
void kokkos_reduce_and_zero_replicas(std::span<T> replicas, std::span<T> dest,
                                     std::size_t partition = 512u,
                                     bool overwrite = false) {
  constexpr std::size_t block = 512u;
  auto const n_values = dest.size();
  // nothing to reduce, e.g. one thread when replica 0 is the destination
  if (n_values == 0u or (replicas.empty() and not overwrite)) {
    return;
  }
  assert(partition > 0u);
  assert(replicas.size() % n_values == 0u);
  auto const n_replicas = replicas.size() / n_values;
  assert(n_replicas > 0u or not overwrite);
  auto const n_partitions = (n_values + partition - 1u) / partition;
  auto *const rep = replicas.data();
  auto *const out = dest.data();
  kokkos_parallel_range_for<ExecutionSpace>(
      "ReduceAndZeroReplicas", std::size_t{0}, n_partitions,
      [rep, out, n_replicas, n_values, partition,
       overwrite](std::size_t const p) {
        auto const p_begin = p * partition;
        auto const p_end = std::min(p_begin + partition, n_values);
        for (auto begin = p_begin; begin < p_end; begin += block) {
          auto const end = std::min(begin + block, p_end);
          // auto-vectorized; a forced omp simd hint is an error under Clang
          // with -ftrapping-math (ESPRESSO_BUILD_WITH_FPE)
          std::size_t t = 0u;
          if (overwrite) {
            for (std::size_t i = begin; i < end; ++i) {
              out[i] = rep[i];
              rep[i] = T{0};
            }
            t = 1u;
          }
          for (; t < n_replicas; ++t) {
            auto *const rep_t = rep + t * n_values;
            for (std::size_t i = begin; i < end; ++i) {
              out[i] += rep_t[i];
              rep_t[i] = T{0};
            }
          }
        }
      });
  ExecutionSpace{}.fence();
}

/**
 * @brief Same as @c Kokkos::Experimental::contribute, but also zeroes the
 * replicas, so that they need no @c reset() before the next scatter.
 * If @p dest is replica 0 of @p scatter_view (one thread: the only replica),
 * it already holds its own contribution. Only the other replicas are added
 * to it and zeroed, so with one thread the reduction does nothing.
 */
template <class View, class ScatterView>
void kokkos_contribute_and_zero_replicas(View &dest,
                                         ScatterView const &scatter_view) {
  auto replicas = kokkos_scatter_view_replicas(scatter_view);
  if (replicas.empty()) {
    Kokkos::Experimental::contribute(dest, scatter_view);
    return;
  }
  // skip replica 0, which is @p dest
  if (replicas.data() == dest.data()) {
    replicas = replicas.subspan(dest.size());
  }
  static_assert(
      std::is_same_v<typename ScatterView::original_view_type::array_layout,
                     typename View::array_layout>);
  assert(scatter_view.subview().size() == dest.size());
  assert(dest.span_is_contiguous());
  kokkos_reduce_and_zero_replicas<typename ScatterView::execution_space>(
      replicas, std::span(dest.data(), dest.size()));
}
