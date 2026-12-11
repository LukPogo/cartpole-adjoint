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

struct SimulationType {
  Analysis option = Analysis::dynamics;
  SolverType solver_type = SolverType::rk4;
};

struct AdjointParameters {
  double b_phi2 = 1.;
  double b_phi3 = 1.;
  double b_u = 1.;
  int max_iter = 200;
  double alpha_scaling_coefficient = 0.5;
  double relative_gradient_tolerance = 1e-3;
  double bt_phi2 = 1.;
  double bt_phi3 = 1.;
  double bt_x1 = 1.;
  double bt_v1 = 1.;
  double bt_v2 = 1.;
  double bt_v3 = 1.;
  int stagnation_window = 50;
  double relative_cost_tolerance = 1e-4;
  int max_backtracking_i = 10;
};

struct Scenario {
  std::string name{};
  Eigen::Vector3d theta_init = {0, -std::numbers::pi / 2,
                                -std::numbers::pi / 2};
  SimulationType sim_type;
  SimulationTimeParameters sim_time;
  BaumgarteParameters baumgarte;
  double force_value = 2;
  AdjointParameters adjoint;
};

namespace simulation_scenarios {
extern const Scenario basic_rk4;
extern const Scenario basic_implicit_euler;
extern const Scenario test_finite_adjoint;
extern const Scenario adjoint_implicit_euler_debug;
extern const Scenario adjoint_implicit_euler;
} // namespace simulation_scenarios

std::string analysis_to_string(const Analysis &analysis);
std::string solver_type_to_string(const SolverType &solver_type);