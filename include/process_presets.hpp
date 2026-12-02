#pragma once

#include "layout.hpp"
#include "model.hpp"
#include "presets.hpp"

#include "simulation.hpp"

#include <Eigen/Dense>

struct ProcessedPreset {
  Eigen::VectorXd u;
  SimulationParameters sim_params;
  VectorQV state_init;
  ModelParameters params;
  ModelGeometry geom;
};

DynamicsSimResult
call_proper_dynamics_simulation(const Scenario &scenario,
                                const ProcessedPreset &common_preset);
ProcessedPreset prepare_common_preset(const Scenario &scenario);
