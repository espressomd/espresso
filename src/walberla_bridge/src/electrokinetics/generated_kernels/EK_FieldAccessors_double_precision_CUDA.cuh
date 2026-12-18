/*
 * Copyright (C) 2023-2026 The ESPResSo project
 * Copyright (C) 2020 The waLBerla project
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

// kernel generated with pystencils v1.4+1.ge851f4e, lbmpy v1.4+1.ge9efe34,
// sympy v1.12.1, lbmpy_walberla/pystencils_walberla from waLBerla commit
// 244dc11fb9b78b866c81c41033eb4a94fce98515

/*
 * Lattice field accessors.
 * Adapted from the waLBerla source file
 * https://i10git.cs.fau.de/walberla/walberla/-/blob/a16141524c58ab88386e2a0f8fdd7c63c5edd704/python/lbmpy_walberla/templates/LatticeModel.tmpl.h
 */

#pragma once

#include <walberla/core/DataTypes.h>
#include <walberla/core/cell/Cell.h>
#include <walberla/core/cell/CellInterval.h>
#include <walberla/core/math/Matrix3.h>
#include <walberla/core/math/Vector3.h>

#include <walberla/gpu/GPUField.h>

#include <array>
#include <tuple>
#include <vector>

namespace walberla {
namespace ek {
namespace accessor {

namespace Scalar {
/** @brief Get value from a single cell. */
double get(gpu::GPUField<double> const *field, Cell const &cell);
/** @brief Set value on a single cell. */
void set(gpu::GPUField<double> *field, double value, Cell const &cell);
/** @brief Add value to a single cell. */
void add(gpu::GPUField<double> *field, double value, Cell const &cell);
/** @brief Initialize all cells with the same value. */
void initialize(gpu::GPUField<double> *field, double value);
/** @brief Add value to all cells. */
void add_to_all(gpu::GPUField<double> *field, double value);
/** @brief Get values from a cell interval. */
std::vector<double> get(gpu::GPUField<double> const *ield,
                        CellInterval const &ci);
/** @brief Set values on a cell interval. */
void set(gpu::GPUField<double> *field, std::vector<double> const &values,
         CellInterval const &ci);

} // namespace Scalar

namespace Vector {
/** @brief Get value from a single cell. */
Vector3<double> get(gpu::GPUField<double> const *field, Cell const &cell);
/** @brief Set value on a single cell. */
void set(gpu::GPUField<double> *field, Vector3<double> const &vec,
         Cell const &cell);
/** @brief Add value to a single cell. */
void add(gpu::GPUField<double> *field, Vector3<double> const &vec,
         Cell const &cell);
/** @brief Initialize all cells with the same value. */
void initialize(gpu::GPUField<double> *field, Vector3<double> const &vec);
/** @brief Add value to all cells. */
void add_to_all(gpu::GPUField<double> *field, Vector3<double> const &vec);
/** @brief Get values from a cell interval. */
std::vector<double> get(gpu::GPUField<double> const *vec_field,
                        CellInterval const &ci);
/** @brief Set values on a cell interval. */
void set(gpu::GPUField<double> *vec_field, std::vector<double> const &values,
         CellInterval const &ci);

} // namespace Vector

namespace Flux {
/** @brief Get value from a single cell. */
std::array<double, 13> get(gpu::GPUField<double> const *flux_field,
                           Cell const &cell);

/** @brief Initialize all cells with the same value. */
void initialize(gpu::GPUField<double> *flux_field,
                std::array<double, 13> const &flux);
/** @brief Get values from a cell interval. */
std::vector<double> get(gpu::GPUField<double> const *flux_field,
                        CellInterval const &ci);

/** @brief Get flux vector from a single cell. */
Vector3<double> get_vector(gpu::GPUField<double> const *flux_field,
                           Cell const &cell);

/** @brief Get flux vector from a cell interval. */
std::vector<double> get_vector(gpu::GPUField<double> const *flux_field,
                               CellInterval const &ci);

} // namespace Flux

} // namespace accessor
} // namespace ek
} // namespace walberla
