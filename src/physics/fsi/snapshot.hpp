#pragma once
#include "eonsim/fsi.hpp"

namespace eonsim::fsi_detail {
struct FsiAcceptedState;

/// Extract accepted fields on a fixed partition. Reuse the result's geometry
/// topology and field buffers across output steps of the same solve.
template<bool Elastic>
void extract_snapshot(const MeshPartition& mesh,const FsiConfig& config,bool alpha,
                      const FsiAcceptedState& accepted,FsiResult& result);
} // namespace eonsim::fsi_detail
