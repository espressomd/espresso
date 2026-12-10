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

#include "BondTable.hpp"
#include "cell_system/ParticleDecomposition.hpp"

#include <span>
#include <vector>

/**
 * @brief Migration of the bonds of the particles moving to another MPI
 * rank: the bonds travel with the particles (@ref BondTable::extract(),
 * @ref BondTable::insert()).
 */
class BondMigration final : public ParticleMigration {
public:
  explicit BondMigration(BondTable &bond_table) : m_bond_table{bond_table} {}

  void pack(int pid, std::vector<int> &buffer) override {
    m_bond_table.extract(pid, buffer);
  }

  std::span<const int> unpack(int pid, std::span<const int> buffer) override {
    return m_bond_table.insert(pid, buffer);
  }

private:
  BondTable &m_bond_table;
};
