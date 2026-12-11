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
inline const Scenario basic_rk4{
    .name{"basic_rk4"}, .baumgarte{.enabled = true, .alpha = 5, .beta = 5}};
inline const Scenario basic_implicit_euler{
    .name{"basic_implicit_euler"},
    .sim_type{.solver_type = SolverType::implicit_euler}};
inline const Scenario test_finite_adjoint{
    .name{"test_finite_adjoint"},
    .sim_type{.solver_type = SolverType::implicit_euler},
    .sim_time{.t0 = 0, .tk = 0.2, .h = 1e-3},
    .adjoint{.b_phi2{1},
             .b_phi3{2},
             .b_u{3},
             .max_iter{3000},
             .alpha_scaling_coefficient{1.},
             .relative_gradient_tolerance{1e-4},
             .bt_phi2{7},
             .bt_phi3{8},
             .bt_x1{9},
             .bt_v1{4},
             .bt_v2{5},
             .bt_v3{6},
             .max_backtracking_i{10}}};

inline const Scenario adjoint_implicit_euler_debug{
    .name{"adjoint_implicit_euler_debug"},
    .sim_type{.option = Analysis::adjoint,
              .solver_type = SolverType::implicit_euler},
    .sim_time{.t0 = 0, .tk = .2, .h = 1e-3}};
inline const Scenario adjoint_implicit_euler{
    .name{"adjoint_implicit_euler"},
    .sim_type{.option = Analysis::adjoint,
              .solver_type = SolverType::implicit_euler},
    .sim_time{.t0 = 0, .tk = 2, .h = 1e-3},
    .adjoint{.b_phi2{3.65},
             .b_phi3{3.65},
             .b_u{0.0025},
             .max_iter{3000},
             .alpha_scaling_coefficient{1.},
             .relative_gradient_tolerance{1e-4},
             .bt_phi2{100.},
             .bt_phi3{100.},
             .bt_x1{100.},
             .bt_v1{100.},
             .bt_v2{100.},
             .bt_v3{100.},
             .max_backtracking_i{10}}};
} // namespace simulation_scenarios

std::string analysis_to_string(const Analysis &analysis);
std::string solver_type_to_string(const SolverType &solver_type);