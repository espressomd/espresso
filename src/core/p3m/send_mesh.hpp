/*
 * Copyright (C) 2010-2026 The ESPResSo project
 * Copyright (C) 2002,2003,2004,2005,2006,2007,2008,2009,2010
 *   Max-Planck-Institute for Polymer Research, Theory Group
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

#if defined(ESPRESSO_P3M) or defined(ESPRESSO_DP3M)

#include "p3m/common.hpp"

#include <utils/Vector.hpp>

#include <boost/mpi/communicator.hpp>

#include <span>
#include <vector>

/** @brief P3M halo communicator. */
template <typename FloatType> class p3m_send_mesh {
  enum Requests {
    REQ_P3M_INIT = 200,
    REQ_P3M_GATHER = 201,
    REQ_P3M_SPREAD = 202
  };
  /** dimension of sub meshes to send. */
  int s_dim[6][3];
  /** lower left corners of sub meshes to send. */
  int s_ld[6][3];
  /** upper right corners of sub meshes to send. */
  int s_ur[6][3];
  /** sizes for send buffers. */
  int s_size[6];
  /** dimension of sub meshes to recv. */
  int r_dim[6][3];
  /** lower left corners of sub meshes to recv. */
  int r_ld[6][3];
  /** upper right corners of sub meshes to recv. */
  int r_ur[6][3];
  /** sizes for recv buffers. */
  int r_size[6];
  /** maximal size for send/recv buffers (both directions of a dimension). */
  int max = -1;

  /** vector to store grid points to send. */
  std::vector<FloatType> send_grid;
  /** vector to store grid points to recv */
  std::vector<FloatType> recv_grid;
  /**
   * @brief Can exchange halo in-place.
   * With 1 MPI rank, all 6 neighbors are rank 0, and when each send block
   * and its matching receive block have the same shape and don't overlap, the
   * received block of each direction is a disjoint block of the same mesh:
   * exchange in-place, without buffers.
   */
  bool self_exchange = false;

  /**
   * Exchange halo blocks with both neighbors along one dimension.
   * Send buffer layout: [to left | to right],
   * recv buffer layout: [from right | from left].
   */
  void exchange(boost::mpi::communicator const &comm, int left, int right,
                int send_left, int send_right, int recv_right, int recv_left,
                int tag);

public:
  /**
   * @brief Whether the halo exchange is done in-place on this rank,
   * i.e. the halo layers are periodic images of the local mesh.
   */
  bool is_self_exchange() const { return self_exchange; }
  void resize(boost::mpi::communicator const &comm,
              P3MLocalMesh const &local_mesh);
  void gather_grid(boost::mpi::communicator const &comm,
                   std::span<FloatType *> meshes, Utils::Vector3i const &dim);
  void gather_grid(boost::mpi::communicator const &comm, FloatType *mesh,
                   Utils::Vector3i const &dim) {
    gather_grid(comm, std::span(&mesh, 1u), dim);
  }
  void spread_grid(boost::mpi::communicator const &comm,
                   std::span<FloatType *> meshes, Utils::Vector3i const &dim);
  void spread_grid(boost::mpi::communicator const &comm, FloatType *mesh,
                   Utils::Vector3i const &dim) {
    spread_grid(comm, std::span(&mesh, 1u), dim);
  }
};

#endif // defined(ESPRESSO_P3M) or defined(ESPRESSO_DP3M)
