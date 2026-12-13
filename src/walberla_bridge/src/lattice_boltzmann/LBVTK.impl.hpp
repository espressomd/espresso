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

/**
 * @file
 * Out-of-class VTK writer registration definition for
 * @ref walberla::LBWalberlaImpl.
 */

#include <field/iterators/IteratorMacros.h>

#include "../utils/vtk_writers.hpp"

#include <memory>
#include <optional>
#include <string>

namespace walberla {

template <typename FlagField_T, typename OutputType = float>
class BoundaryVTKWriter : public vtk::BlockCellDataWriter<OutputType, 1u> {
public:
  using Base = vtk::BlockCellDataWriter<OutputType, 1u>;
  using Base::evaluate;
  BoundaryVTKWriter(ConstBlockDataID const &flag_field_id,
                    std::string const &id, FlagUID const &boundary_flag)
      : vtk::BlockCellDataWriter<OutputType, 1u>(id),
        m_flag_field_id(flag_field_id), m_flag_field(nullptr),
        m_boundary_flag(boundary_flag) {}

protected:
  void configure() override {
    WALBERLA_ASSERT_NOT_NULLPTR(this->block_);
    m_flag_field = this->block_->template getData<FlagField_T>(m_flag_field_id);
    m_boundary_flag_value = m_flag_field->getFlag(m_boundary_flag);
  }

  OutputType evaluate(cell_idx_t const x, cell_idx_t const y,
                      cell_idx_t const z, cell_idx_t const) override {
    WALBERLA_ASSERT_NOT_NULLPTR(m_flag_field);
    return m_flag_field->isFlagSet(x, y, z, m_boundary_flag_value)
               ? OutputType{1}
               : OutputType{0};
  }

  ConstBlockDataID const m_flag_field_id;
  FlagField_T const *m_flag_field;
  FlagUID const m_boundary_flag;
  typename FlagField_T::flag_t m_boundary_flag_value;
};

template <typename FloatType, lbmpy::Arch Architecture>
void LBWalberlaImpl<FloatType, Architecture>::register_vtk_field_writers(
    walberla::vtk::VTKOutput &vtk_obj, LatticeModel::units_map const &units,
    int flag_observables) {
  if (flag_observables & static_cast<int>(OutputVTK::density)) {
    auto const unit_conversion = FloatType_c(units.at("density"));
    auto const blocks = m_lattice->get_blocks();
    WALBERLA_ASSERT_NOT_NULLPTR(blocks);
    auto density_writer =
        std::make_shared<BufferedFieldVTKWriter<FloatType, 1u>>(
            "density", unit_conversion);
    auto before_function = [this, blocks, density_writer]() {
      for (auto &block : *blocks) {
        auto *pdf_field = block.template getData<PdfField>(m_pdf_field_id);
        auto const bci = pdf_field->xyzSize();
        density_writer->set_content(
            block, lbm::accessor::Density::get(pdf_field, m_density, bci),
            Vector3<uint_t>(bci.xSize(), bci.ySize(), bci.zSize()));
      }
    };
    vtk_obj.addBeforeFunction(std::move(before_function));
    vtk_obj.addCellDataWriter(density_writer);
  }
  if (flag_observables & static_cast<int>(OutputVTK::velocity_vector)) {
    auto const unit_conversion = FloatType_c(units.at("velocity"));
    auto const blocks = m_lattice->get_blocks();
    WALBERLA_ASSERT_NOT_NULLPTR(blocks);
    auto velocity_writer =
        std::make_shared<BufferedFieldVTKWriter<FloatType, 3u>>(
            "velocity_vector", unit_conversion);
    auto before_function = [this, blocks, velocity_writer]() {
      for (auto &block : *blocks) {
        auto *velocity_field =
            block.template getData<VectorField>(m_velocity_field_id);

        auto const offset = m_lattice->get_block_corner(block, true);
        auto const *flag_field =
            block.template getData<FlagField>(m_flag_field_id);
        auto const boundary_flag = flag_field->getFlag(Boundary_flag);
        WALBERLA_FOR_ALL_CELLS_XYZ(flag_field, {
          if (flag_field->isFlagSet(x, y, z, boundary_flag)) {
            Cell const global(offset[0] + x, offset[1] + y, offset[2] + z);
            auto const &vel = m_boundary->get_node_value_at_boundary(global);
            Cell const local(x, y, z);
            lbm::accessor::Vector::set(velocity_field, vel, local);
          }
        }) // WALBERLA_FOR_ALL_CELLS_XYZ

        auto const bci = velocity_field->xyzSize();
        velocity_writer->set_content(
            block, lbm::accessor::Vector::get(velocity_field, bci),
            Vector3<uint_t>(bci.xSize(), bci.ySize(), bci.zSize()));
      }
    };

    vtk_obj.addBeforeFunction(std::move(before_function));
    vtk_obj.addCellDataWriter(velocity_writer);
  }
  if (flag_observables & static_cast<int>(OutputVTK::pressure_tensor)) {
    auto const unit_conversion = FloatType_c(units.at("pressure"));
    auto const blocks = m_lattice->get_blocks();
    WALBERLA_ASSERT_NOT_NULLPTR(blocks);
    auto pressure_writer =
        std::make_shared<BufferedFieldVTKWriter<FloatType, 9u>>(
            "pressure_tensor", unit_conversion);
    auto before_function = [this, blocks, pressure_writer]() {
      for (auto &block : *blocks) {
        auto *pdf_field = block.template getData<PdfField>(m_pdf_field_id);
        auto const bci = pdf_field->xyzSize();
        auto values =
            lbm::accessor::PressureTensor::get(pdf_field, m_density, bci);
        for (std::size_t n = 0u; n < values.size(); n += 9u) {
          pressure_tensor_correction(
              std::span<FloatType, 9ul>(&values[n], 9ul));
        }
        pressure_writer->set_content(
            block, std::move(values),
            Vector3<uint_t>(bci.xSize(), bci.ySize(), bci.zSize()));
      }
    };
    vtk_obj.addBeforeFunction(std::move(before_function));
    vtk_obj.addCellDataWriter(pressure_writer);
  }
  if (flag_observables & static_cast<int>(OutputVTK::boundary)) {
    vtk_obj.addCellDataWriter(
        std::make_shared<BoundaryVTKWriter<FlagField, float>>(
            m_flag_field_id, "boundary", Boundary_flag));
  }
}

} // namespace walberla
