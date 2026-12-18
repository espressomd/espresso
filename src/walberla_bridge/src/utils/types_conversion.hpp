/*
 * Copyright (C) 2020-2026 The ESPResSo project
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

#include <walberla/core/DataTypes.h>
#include <walberla/core/cell/Cell.h>
#include <walberla/core/math/Matrix3.h>
#include <walberla/core/math/Vector3.h>

#include <utils/Vector.hpp>

#include <type_traits>

namespace walberla {

template <typename T, typename U = T> inline U es2walberla(T const &v) {
  static_assert(std::is_arithmetic_v<T> and std::is_arithmetic_v<U>,
                "a partial specialization of es2walberla is missing for the "
                "type you are trying to convert");
  return numeric_cast<U>(v);
}
template <> inline Vector3<float> es2walberla(Utils::Vector3d const &v) {
  return Vector3<float>{numeric_cast<float>(v[0]), numeric_cast<float>(v[1]),
                        numeric_cast<float>(v[2])};
}
template <> inline Vector3<double> es2walberla(Utils::Vector3d const &v) {
  return Vector3<double>{v[0], v[1], v[2]};
}

template <typename T> auto to_vector3d(Vector3<T> const &v) noexcept {
  return Utils::Vector3d{Utils::detail::carray_alias<double, 3u>{
      static_cast<double>(v[0]), static_cast<double>(v[1]),
      static_cast<double>(v[2])}};
}

inline Utils::Vector3i to_vector3i(Vector3<int> const &v) noexcept {
  return Utils::Vector3i{
      Utils::detail::carray_alias<int, 3u>{v[0], v[1], v[2]}};
}

inline Utils::Vector3i to_vector3i(Cell const &v) noexcept {
  return Utils::Vector3i{
      Utils::detail::carray_alias<int, 3u>{v.x(), v.y(), v.z()}};
}

template <typename T> auto to_vector3(Utils::Vector3d const &v) noexcept {
  return Vector3<T>{static_cast<T>(v[0]), static_cast<T>(v[1]),
                    static_cast<T>(v[2])};
}

template <typename T> auto to_vector9d(Matrix3<T> const &m) noexcept {
  return Utils::VectorXd<9>{Utils::detail::carray_alias<double, 9u>{
      static_cast<double>(m[0]), static_cast<double>(m[1]),
      static_cast<double>(m[2]), static_cast<double>(m[3]),
      static_cast<double>(m[4]), static_cast<double>(m[5]),
      static_cast<double>(m[6]), static_cast<double>(m[7]),
      static_cast<double>(m[8])}};
}

} // namespace walberla
