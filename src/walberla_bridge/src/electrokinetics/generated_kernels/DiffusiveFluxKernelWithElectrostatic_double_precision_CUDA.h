//======================================================================================================================
//
//  This file is part of waLBerla. waLBerla is free software: you can
//  redistribute it and/or modify it under the terms of the GNU General Public
//  License as published by the Free Software Foundation, either version 3 of
//  the License, or (at your option) any later version.
//
//  waLBerla is distributed in the hope that it will be useful, but WITHOUT
//  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
//  for more details.
//
//  You should have received a copy of the GNU General Public License along
//  with waLBerla (see COPYING.txt). If not, see <http://www.gnu.org/licenses/>.
//
//! \\file DiffusiveFluxKernelWithElectrostatic_double_precision_CUDA.h
//! \\author pystencils
//======================================================================================================================

// kernel generated with pystencils v1.4+1.ge851f4e, lbmpy v1.4+1.ge9efe34,
// sympy v1.12.1, lbmpy_walberla/pystencils_walberla from waLBerla commit
// 007e77e077ad9d22b5eed6f3d3118240993e553c

#pragma once
#include "walberla/core/DataTypes.h"
#include "walberla/core/logging/Logging.h"

#include "walberla/gpu/GPUField.h"
#include "walberla/gpu/GPUWrapper.h"

#include "walberla/domain_decomposition/BlockDataID.h"
#include "walberla/domain_decomposition/IBlock.h"
#include "walberla/domain_decomposition/StructuredBlockStorage.h"
#include "walberla/field/SwapableCompare.h"

#include <functional>
#include <unordered_map>

#ifdef __GNUC__
#define RESTRICT __restrict__
#else
#define RESTRICT
#endif

#if (defined WALBERLA_CXX_COMPILER_IS_GNU) ||                                  \
    (defined WALBERLA_CXX_COMPILER_IS_CLANG)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wreorder"
#endif

namespace walberla {
namespace pystencils {

class DiffusiveFluxKernelWithElectrostatic_double_precision_CUDA {
public:
  DiffusiveFluxKernelWithElectrostatic_double_precision_CUDA(
      BlockDataID jID_, BlockDataID phiID_, BlockDataID rhoID_, double D,
      double f_ext_0, double f_ext_1, double f_ext_2, double kT, double z)
      : jID(jID_), phiID(phiID_), rhoID(rhoID_), D_(D), f_ext_0_(f_ext_0),
        f_ext_1_(f_ext_1), f_ext_2_(f_ext_2), kT_(kT), z_(z) {}

  void run(IBlock *block, gpuStream_t stream = nullptr);

  void runOnCellInterval(const shared_ptr<StructuredBlockStorage> &blocks,
                         const CellInterval &globalCellInterval,
                         cell_idx_t ghostLayers, IBlock *block,
                         gpuStream_t stream = nullptr);

  void operator()(IBlock *block, gpuStream_t stream = nullptr) {
    run(block, stream);
  }

  static std::function<void(IBlock *)> getSweep(
      const shared_ptr<
          DiffusiveFluxKernelWithElectrostatic_double_precision_CUDA> &kernel) {
    return [kernel](IBlock *b) { kernel->run(b); };
  }

  static std::function<void(IBlock *, gpuStream_t)> getSweepOnCellInterval(
      const shared_ptr<
          DiffusiveFluxKernelWithElectrostatic_double_precision_CUDA> &kernel,
      const shared_ptr<StructuredBlockStorage> &blocks,
      const CellInterval &globalCellInterval, cell_idx_t ghostLayers = 1) {
    return [kernel, blocks, globalCellInterval,
            ghostLayers](IBlock *b, gpuStream_t stream = nullptr) {
      kernel->runOnCellInterval(blocks, globalCellInterval, ghostLayers, b,
                                stream);
    };
  }

  std::function<void(IBlock *)> getSweep(gpuStream_t stream = nullptr) {
    return [this, stream](IBlock *b) { this->run(b, stream); };
  }

  std::function<void(IBlock *)>
  getSweepOnCellInterval(const shared_ptr<StructuredBlockStorage> &blocks,
                         const CellInterval &globalCellInterval,
                         cell_idx_t ghostLayers = 1,
                         gpuStream_t stream = nullptr) {
    return [this, blocks, globalCellInterval, ghostLayers, stream](IBlock *b) {
      this->runOnCellInterval(blocks, globalCellInterval, ghostLayers, b,
                              stream);
    };
  }

  void configure(const shared_ptr<StructuredBlockStorage> & /*blocks*/,
                 IBlock * /*block*/) {}

  inline double getD() const { return D_; }
  inline double getF_ext_0() const { return f_ext_0_; }
  inline double getF_ext_1() const { return f_ext_1_; }
  inline double getF_ext_2() const { return f_ext_2_; }
  inline double getKt() const { return kT_; }
  inline double getZ() const { return z_; }
  inline void setD(const double value) { D_ = value; }
  inline void setF_ext_0(const double value) { f_ext_0_ = value; }
  inline void setF_ext_1(const double value) { f_ext_1_ = value; }
  inline void setF_ext_2(const double value) { f_ext_2_ = value; }
  inline void setKt(const double value) { kT_ = value; }
  inline void setZ(const double value) { z_ = value; }

private:
  BlockDataID jID;
  BlockDataID phiID;

public:
  inline void setPhiID(BlockDataID phiID_) { phiID = phiID_; }

private:
  BlockDataID rhoID;
  double D_;
  double f_ext_0_;
  double f_ext_1_;
  double f_ext_2_;
  double kT_;
  double z_;
};

} // namespace pystencils
} // namespace walberla

#if (defined WALBERLA_CXX_COMPILER_IS_GNU) ||                                  \
    (defined WALBERLA_CXX_COMPILER_IS_CLANG)
#pragma GCC diagnostic pop
#endif
