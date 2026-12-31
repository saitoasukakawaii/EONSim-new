#pragma once
#include "../../core/gpu_device.hpp"
#include <petscksp.h>
#include <memory>

namespace eonsim::gpu {
struct Team;
struct Stream;
class DeviceOperator;
using OperatorFactory=std::unique_ptr<DeviceOperator>(*)(const Team&,Stream&);

/// Install after the final KSPSetFromOptions and PC recipe, before the first setup.
/// Retains the PC, convergence test, tolerances, monitors and PETSc-owned result.
/// The default uses assembled AIJ. A shell owner may supply its device action.
void configure(KSP solver,const Options& options,OperatorFactory factory=nullptr);
} // namespace eonsim::gpu
