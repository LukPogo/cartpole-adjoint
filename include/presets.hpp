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
inline const Scenario basic_rk4{
    .name{"basic_rk4"}, .baumgarte{.enabled = true, .alpha = 5, .beta = 5}};
inline const Scenario basic_implicit_euler{
    .name{"basic_implicit_euler"},
    .sim_type{.solver_type = SolverType::implicit_euler}};
inline const Scenario test_finite_adjoint{
    .sim_type{.solver_type = SolverType::implicit_euler},
    .sim_time{.t0 = 0, .tk = 0.2, .h = 1e-3}};

inline const Scenario adjoint_implicit_euler{
    .name{"adjoint_implicit_euler"},
    .sim_type{.option = Analysis::adjoint,
              .solver_type = SolverType::implicit_euler},
    .sim_time{.t0 = 0, .tk = 0.2, .h = 1e-3}};
} // namespace simulation_scenarios

std::string analysis_to_string(const Analysis &analysis);
std::string solver_type_to_string(const SolverType &solver_type);