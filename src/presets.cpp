#include "presets.hpp"
#include <stdexcept>

namespace simulation_scenarios {
const Scenario basic_rk4{.name{"basic_rk4"},
                         .baumgarte{.enabled = true, .alpha = 5, .beta = 5}};
const Scenario basic_implicit_euler{
    .name{"basic_implicit_euler"},
    .sim_type{.solver_type = SolverType::implicit_euler}};
const Scenario test_finite_adjoint{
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
const Scenario adjoint_implicit_euler_debug{
    .name{"adjoint_implicit_euler_debug"},
    .sim_type{.option = Analysis::adjoint,
              .solver_type = SolverType::implicit_euler},
    .sim_time{.t0 = 0, .tk = .2, .h = 1e-3}};
const Scenario adjoint_implicit_euler{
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

std::string analysis_to_string(const Analysis &analysis) {
  switch (analysis) {
  case Analysis::dynamics:
    return "dynamics";
  case Analysis::adjoint:
    return "adjoint";
  case Analysis::mpc:
    return "mpc";
  }
  throw std::logic_error("improper analysis type provided");
}

std::string solver_type_to_string(const SolverType &solver_type) {
  switch (solver_type) {
  case SolverType::rk4:
    return "rk4";
  case SolverType::implicit_euler:
    return "implicit_euler";
  case SolverType::newmark:
    return "newmark";
  }
  throw std::logic_error("improper solver type provided");
}
