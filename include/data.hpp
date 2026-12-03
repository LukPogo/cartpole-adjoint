#pragma once

#include <highfive/eigen.hpp>
#include <highfive/highfive.hpp>

#include <Eigen/Dense>

#include "analysis.hpp"
#include "presets.hpp"
#include "simulation.hpp"

void save_simulation(const Scenario &scenario, const DynamicsSimResult &res,
                     const PostSimulationData &data);