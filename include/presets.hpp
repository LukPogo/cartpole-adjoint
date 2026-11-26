#pragma once

#include <Eigen/Dense>
#include <numbers>

enum class Analysis { dynamics, adjoint, mpc };
enum class SolverType { rk4, implicit_euler, newmark };

struct BaumgarteParameters {
  bool enabled = true;
  double alpha = 5;
  double beta = 5;
};

struct SimulationTimeParameters {
  double t0 = 0;
  double tk = 10;
  double h = 0.001;
};

struct InputValue {
  double const_force = 2;
};

struct IndependentCoordinates {
  Eigen::Vector3d independent_init = {0, -std::numbers::pi / 2,
                                      -std::numbers::pi / 2};
};

struct SimulationType {
  Analysis option = Analysis::dynamics;
  SolverType solver_type = SolverType::rk4;
};

struct Scenario {
  IndependentCoordinates in_coords;
  SimulationType sim_type;
  SimulationTimeParameters sim_time;
  BaumgarteParameters baumgarte;
  InputValue input;
};

namespace simulation_scenarios {
inline const Scenario basic{};
}
