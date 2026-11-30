/*
 * Copyright (C) 2019-2026 The ESPResSo project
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

#include <core/DataTypes.h>
#include <core/debug/Debug.h>
#include <core/math/Vector3.h>
#include <domain_decomposition/IBlock.h>
#include <vtk/BlockCellDataWriter.h>

#include <cstddef>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace walberla {

/**
 * @brief VTK writer for field data buffered per block.
 * A VTK before-function copies the field data of each local block into
 * a buffer with @c set_content(). The writer then exports, for each block,
 * the buffer of that block, multiplied by a unit conversion factor.
 * @tparam FloatType   Precision of the buffered field data.
 * @tparam F_SIZE_ARG  Number of components per cell.
 * @tparam OutputType  VTK output precision.
 */
template <typename FloatType, uint_t F_SIZE_ARG, typename OutputType = float>
class BufferedFieldVTKWriter
    : public vtk::BlockCellDataWriter<OutputType, F_SIZE_ARG> {
public:
  using Base = vtk::BlockCellDataWriter<OutputType, F_SIZE_ARG>;
  using Base::evaluate;

  BufferedFieldVTKWriter(std::string const &id, FloatType unit_conversion)
      : Base(id), m_conversion(unit_conversion) {}

  /**
   * @brief Store the field data of a block.
   * @param block    Block the data belongs to.
   * @param content  Field data in x-major order, @p F_SIZE_ARG values per cell.
   * @param dims     Number of cells of the block in each direction.
   */
  void set_content(IBlock const &block, std::vector<FloatType> content,
                   Vector3<uint_t> const &dims) {
    m_buffers.insert_or_assign(&block, Buffer{std::move(content), dims});
  }

protected:
  void configure() override {
    WALBERLA_ASSERT_NOT_NULLPTR(this->block_);
    WALBERLA_ASSERT(m_buffers.contains(this->block_));
    m_current = &m_buffers.at(this->block_);
  }

  OutputType evaluate(cell_idx_t const x, cell_idx_t const y,
                      cell_idx_t const z, cell_idx_t const f) override {
    WALBERLA_ASSERT_NOT_NULLPTR(m_current);
    auto const &dims = m_current->dims;
    auto const index =
        ((static_cast<std::size_t>(x) * dims[1] + static_cast<std::size_t>(y)) *
             dims[2] +
         static_cast<std::size_t>(z)) *
            F_SIZE_ARG +
        static_cast<std::size_t>(f);
    return numeric_cast<OutputType>(m_conversion * m_current->content[index]);
  }

private:
  struct Buffer {
    std::vector<FloatType> content;
    Vector3<uint_t> dims;
  };
  FloatType m_conversion;
  std::unordered_map<IBlock const *, Buffer> m_buffers;
  Buffer const *m_current = nullptr;
};

} // namespace walberla
