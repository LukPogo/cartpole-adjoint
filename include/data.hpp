#pragma once

#include <Eigen/Dense>

#include "analysis.hpp"
#include "optimization.hpp"
#include "presets.hpp"
#include "simulation.hpp"

void save_simulation(const Scenario &scenario, const DynamicsSimResult &res,
                     const PostSimulationData &data);

void save_adjoint(const Scenario &adjoint_scenario,
                  const AdjointOptimizationResult &adjoint_res,
                  const PostSimulationData &data);