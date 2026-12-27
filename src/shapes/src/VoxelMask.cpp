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

#include <shapes/VoxelMask.hpp>

#include <utils/Vector.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace Shapes {

VoxelMask::Region VoxelMask::stored_region(Geometry const &g,
                                           Utils::Vector3d const &local_lower,
                                           Utils::Vector3d const &local_upper) {
  Region region;
  for (int a = 0; a < 3; ++a) {
    auto const lower = static_cast<int>(std::floor(
                           (local_lower[a] - g.origin[a]) / g.voxel_size)) -
                       g.halo;
    auto const upper = static_cast<int>(std::ceil(
                           (local_upper[a] - g.origin[a]) / g.voxel_size)) +
                       g.halo;
    region.lower[a] = lower;
    region.extent[a] = upper - lower;
  }
  return region;
}

int VoxelMask::mask_index(Geometry const &g, int axis, int j) {
  auto const h = g.voxel_size;
  auto c = g.origin[axis] + (j + 0.5) * h;
  if (g.periodic[axis]) {
    c -= std::floor(c / g.box_l[axis]) * g.box_l[axis];
  } else if (c < 0. or c >= g.box_l[axis]) {
    return -1;
  }
  auto const m = static_cast<int>(std::floor((c - g.origin[axis]) / h));
  return (m >= 0 and m < g.mask_shape[axis]) ? m : -1;
}

void VoxelMask::set_geometry(Geometry const &g) {
  m_geometry = g;
  m_region = {};
  m_bits.clear();
  m_bits.shrink_to_fit();
  // offsets of the rows along z in the search range, nearest first
  m_rows.clear();
  auto const gap = [](int d) { return std::max(std::abs(d) - 1, 0); };
  for (int di = -g.halo; di <= g.halo; ++di) {
    for (int dj = -g.halo; dj <= g.halo; ++dj) {
      m_rows.push_back({di, dj, gap(di) * gap(di) + gap(dj) * gap(dj)});
    }
  }
  std::ranges::stable_sort(m_rows, {}, &RowOffset::bound2);
}

static std::size_t voxel_count(VoxelMask::Region const &region) {
  return static_cast<std::size_t>(region.extent[0]) *
         static_cast<std::size_t>(region.extent[1]) *
         static_cast<std::size_t>(region.extent[2]);
}

void VoxelMask::set_local_data(Region const &region,
                               std::vector<std::uint8_t> const &voxels) {
  if (voxels.size() != voxel_count(region)) {
    throw std::runtime_error("VoxelMask: data size does not match the region");
  }
  allocate_local_data(region);
  set_local_block({0, 0, 0}, region.extent, voxels);
}

void VoxelMask::allocate_local_data(Region const &region) {
  m_region = region;
  m_bits.assign((voxel_count(region) + 63) / 64, std::uint64_t{0});
  m_bits.shrink_to_fit();
}

void VoxelMask::set_local_block(Utils::Vector3i const &lower,
                                Utils::Vector3i const &extent,
                                std::vector<std::uint8_t> const &voxels) {
  auto const &e = m_region.extent;
  for (int a = 0; a < 3; ++a) {
    if (lower[a] < 0 or extent[a] < 0 or lower[a] + extent[a] > e[a]) {
      throw std::runtime_error("VoxelMask: block lies outside of the region");
    }
  }
  if (voxels.size() != voxel_count({lower, extent})) {
    throw std::runtime_error("VoxelMask: data size does not match the block");
  }
  std::size_t n = 0;
  for (int i = 0; i < extent[0]; ++i) {
    for (int j = 0; j < extent[1]; ++j) {
      auto bit = (static_cast<std::size_t>(lower[0] + i) *
                      static_cast<std::size_t>(e[1]) +
                  static_cast<std::size_t>(lower[1] + j)) *
                     static_cast<std::size_t>(e[2]) +
                 static_cast<std::size_t>(lower[2]);
      for (int k = 0; k < extent[2]; ++k, ++n, ++bit) {
        auto const mask = std::uint64_t{1} << (bit % 64);
        if (voxels[n]) {
          m_bits[bit / 64] |= mask;
        } else {
          m_bits[bit / 64] &= ~mask;
        }
      }
    }
  }
}

void VoxelMask::on_local_geometry_change() {
  if (m_loader) {
    m_loader(*this);
  }
}

std::size_t VoxelMask::local_voxel_count() const {
  return voxel_count(m_region);
}

std::size_t VoxelMask::local_memory_bytes() const {
  return m_bits.capacity() * sizeof(std::uint64_t);
}

bool VoxelMask::solid(Utils::Vector3i const &index) const {
  auto const i = static_cast<std::size_t>(index[0] - m_region.lower[0]);
  auto const j = static_cast<std::size_t>(index[1] - m_region.lower[1]);
  auto const k = static_cast<std::size_t>(index[2] - m_region.lower[2]);
  auto const n = (i * m_region.extent[1] + j) * m_region.extent[2] + k;
  return ((m_bits[n / 64] >> (n % 64)) & 1u) != 0u;
}

static Utils::Vector3i voxel_of(VoxelMask::Geometry const &g,
                                Utils::Vector3d const &pos) {
  Utils::Vector3i index;
  for (int a = 0; a < 3; ++a) {
    index[a] =
        static_cast<int>(std::floor((pos[a] - g.origin[a]) / g.voxel_size));
  }
  return index;
}

Utils::Vector3d VoxelMask::image_in_region(Utils::Vector3d const &pos) const {
  if (m_bits.empty()) {
    throw std::runtime_error("VoxelMask: no data loaded on this rank");
  }
  auto const &g = m_geometry;
  Utils::Vector3d image = pos;
  for (int a = 0; a < 3; ++a) {
    bool found = false;
    for (int n : {0, -1, 1}) {
      if (n != 0 and not g.periodic[a]) {
        break;
      }
      auto const x = pos[a] + n * g.box_l[a];
      auto const j =
          static_cast<int>(std::floor((x - g.origin[a]) / g.voxel_size));
      if (j >= m_region.lower[a] and
          j < m_region.lower[a] + m_region.extent[a]) {
        image[a] = x;
        found = true;
        break;
      }
    }
    if (not found) {
      throw std::runtime_error(
          "VoxelMask: position outside the local region of this rank");
    }
  }
  return image;
}

bool VoxelMask::is_inside(Utils::Vector3d const &pos) const {
  return solid(voxel_of(m_geometry, image_in_region(pos)));
}

namespace {
/** Word of the bit array, inverted if pore voxels (zero bits) are wanted. */
inline std::uint64_t load_word(std::vector<std::uint64_t> const &bits,
                               std::size_t w, bool want_solid) {
  return want_solid ? bits[w] : ~bits[w];
}

/**
 * @brief First bit in [@p from, @p to] with value @p want_solid.
 * @return Its position, or -1 if there is none (also if @p from > @p to).
 */
std::int64_t find_first(std::vector<std::uint64_t> const &bits,
                        std::int64_t from, std::int64_t to, bool want_solid) {
  if (from > to) {
    return -1;
  }
  auto w = static_cast<std::size_t>(from / 64);
  auto const w_last = static_cast<std::size_t>(to / 64);
  auto word =
      load_word(bits, w, want_solid) & (~std::uint64_t{0} << (from % 64));
  while (true) {
    if (w == w_last) {
      auto const top = to % 64;
      if (top != 63) {
        word &= (std::uint64_t{1} << (top + 1)) - 1u;
      }
      return word ? static_cast<std::int64_t>(w * 64u) + std::countr_zero(word)
                  : -1;
    }
    if (word) {
      return static_cast<std::int64_t>(w * 64u) + std::countr_zero(word);
    }
    word = load_word(bits, ++w, want_solid);
  }
}

/**
 * @brief Last bit in [@p from, @p to] with value @p want_solid.
 * @return Its position, or -1 if there is none (also if @p from > @p to).
 */
std::int64_t find_last(std::vector<std::uint64_t> const &bits,
                       std::int64_t from, std::int64_t to, bool want_solid) {
  if (from > to) {
    return -1;
  }
  auto w = static_cast<std::size_t>(to / 64);
  auto const w_first = static_cast<std::size_t>(from / 64);
  auto word = load_word(bits, w, want_solid);
  if (auto const top = to % 64; top != 63) {
    word &= (std::uint64_t{1} << (top + 1)) - 1u;
  }
  while (true) {
    if (w == w_first) {
      word &= ~std::uint64_t{0} << (from % 64);
      return word ? static_cast<std::int64_t>(w * 64u) + 63 -
                        std::countl_zero(word)
                  : -1;
    }
    if (word) {
      return static_cast<std::int64_t>(w * 64u) + 63 - std::countl_zero(word);
    }
    word = load_word(bits, --w, want_solid);
  }
}
} // namespace

void VoxelMask::calculate_dist(Utils::Vector3d const &pos, double &dist,
                               Utils::Vector3d &vec) const {
  auto const &g = m_geometry;
  auto const h = g.voxel_size;
  auto const p = image_in_region(pos);
  auto const center = voxel_of(g, p);
  auto const query_solid = solid(center);
  // look for solid cubes from a pore, and for pore cubes from a solid
  auto const want_solid = not query_solid;

  // inclusive search range
  Utils::Vector3i lo, hi;
  for (int a = 0; a < 3; ++a) {
    lo[a] = std::max(center[a] - g.halo, m_region.lower[a]);
    hi[a] = std::min(center[a] + g.halo,
                     m_region.lower[a] + m_region.extent[a] - 1);
  }

  // Component of the vector from the cube at @p index to @p p along axis @p a.
  auto const offset = [&](int a, int index) {
    auto const cube_lower = g.origin[a] + index * h;
    return p[a] - std::clamp(p[a], cube_lower, cube_lower + h);
  };

  // The voxels of a row along z share the x and y components of the distance,
  // and the z component grows monotonically away from the center voxel, so
  // only the nearest wanted voxel on either side of it can be closest. Rows
  // are bit runs in m_bits, which bit scans search a word at a time. Equal
  // distances go to the lowest index, as in a lexicographic scan of the
  // search range.
  auto const &e = m_region.extent;
  auto const k_lo = lo[2] - m_region.lower[2];
  auto const k_hi = hi[2] - m_region.lower[2];
  auto const k_c = center[2] - m_region.lower[2];
  auto best = std::numeric_limits<double>::max();
  Utils::Vector3d best_vec{};
  Utils::Vector3i best_index{};
  auto const consider = [&](Utils::Vector3d const &v,
                            Utils::Vector3i const &index) {
    auto const d2 = v.norm2();
    if (d2 < best or
        (d2 == best and
         std::lexicographical_compare(index.begin(), index.end(),
                                      best_index.begin(), best_index.end()))) {
      best = d2;
      best_vec = v;
      best_index = index;
    }
  };
  // m_rows lists the row offsets by their least possible squared distance in
  // the xy plane; the search ends at the first that cannot beat the best
  // voxel. The bound is relaxed slightly against rounding in offset().
  auto const h2 = h * h * (1. - 1e-9);
  for (auto const &row_offset : m_rows) {
    if (row_offset.bound2 * h2 > best) {
      break;
    }
    auto const i = center[0] + row_offset.di;
    auto const j = center[1] + row_offset.dj;
    if (i < lo[0] or i > hi[0] or j < lo[1] or j > hi[1]) {
      continue;
    }
    auto const vx = offset(0, i);
    auto const vy = offset(1, j);
    if (vx * vx + vy * vy > best) {
      continue;
    }
    auto const row = (static_cast<std::int64_t>(i - m_region.lower[0]) * e[1] +
                      static_cast<std::int64_t>(j - m_region.lower[1])) *
                     e[2];
    auto const up = find_first(m_bits, row + k_c, row + k_hi, want_solid);
    auto const down = find_last(m_bits, row + k_lo, row + k_c - 1, want_solid);
    // the lower index first, so that it wins a tie
    for (auto const bit : {down, up}) {
      if (bit >= 0) {
        auto const k = static_cast<int>(bit - row) + m_region.lower[2];
        consider({vx, vy, offset(2, k)}, {i, j, k});
      }
    }
  }

  if (best == std::numeric_limits<double>::max()) {
    dist = far_distance;
    if (query_solid) {
      dist = -dist;
    }
    vec = dist * Utils::Vector3d{1., 0., 0.};
    return;
  }
  dist = query_solid ? -std::sqrt(best) : std::sqrt(best);
  vec = best_vec;
}

} /* namespace Shapes */
