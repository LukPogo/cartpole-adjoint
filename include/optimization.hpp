#pragma once

#include "layout.hpp"

#include "presets.hpp"
#include "process_presets.hpp"
#include "simulation.hpp"
#include <Eigen/Dense>

struct AdjointOptimizationResult {
  DynamicsSimResult dynamics_res_final;
  Eigen::VectorXd J_history;
  Eigen::VectorXd norm_dJ_du_history;
  Eigen::VectorXd time_simulation_history;
  Eigen::VectorXd time_adjoint_history;
};

AdjointOptimizationResult
adjoint_optimization_loop(const ProcessedPreset &proc_preset,
                          const AdjointParameters &adjoint_params);