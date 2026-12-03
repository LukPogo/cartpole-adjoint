#pragma once

#include "dynamics.hpp"
#include <Eigen/Dense>
#include <numbers>
#include <string>

enum class Analysis { dynamics, adjoint, mpc };
enum class SolverType { rk4, implicit_euler, newmark };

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
  std::string name{};
  IndependentCoordinates in_coords;
  SimulationType sim_type;
  SimulationTimeParameters sim_time;
  BaumgarteParameters baumgarte;
  InputValue input;
};

namespace simulation_scenarios {
inline const Scenario basic_rk4{
    .name{"basic_rk4"}, .baumgarte{.enabled = true, .alpha = 5, .beta = 5}};
inline const Scenario basic_implicit_euler{
    .name{"basic_implicit_euler"},
    .sim_type{.solver_type = SolverType::implicit_euler}};
} // namespace simulation_scenarios

std::string analysis_to_string(const Analysis &analysis);
std::string solver_type_to_string(const SolverType &solver_type);