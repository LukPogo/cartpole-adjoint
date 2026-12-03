#pragma once

#include <Eigen/Dense>

#include "analysis.hpp"
#include "presets.hpp"
#include "simulation.hpp"

void save_simulation(const Scenario &scenario, const DynamicsSimResult &res,
                     const PostSimulationData &data);