#pragma once

#include "simulation.hpp"
#include <Eigen/Dense>

struct PhiData {
  Eigen::VectorXd phi_pos;
  Eigen::VectorXd phi_vel;
  Eigen::VectorXd phi_acc;
};

struct PostSimulationData {
  PhiData phi_data;
  Eigen::VectorXd energy_data;
};

PostSimulationData calculate_post_simulation_data(const DynamicsSimResult &sim,
                                                  const ModelParameters &params,
                                                  const ModelGeometry &geom);