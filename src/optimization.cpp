#include "optimization.hpp"
#include "adjoint.hpp"
#include "discrete_dynamics.hpp"
#include "functional.hpp"
#include "simulation.hpp"
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string>

std::string stop_reason_to_string(const OptimizationStopReason stop_reason) {
  switch (stop_reason) {
  case OptimizationStopReason::max_iterations:
    return "max_iterations";
  case OptimizationStopReason::gradient_convergence:
    return "gradient_convergence";
  case OptimizationStopReason::max_line_search:
    return "max_line_search";
  case OptimizationStopReason::stagnation:
    return "stagnation";
  }
  throw std::logic_error("improper otpimization stop reason type provided");
}

AdjointOptimizationResult
adjoint_optimization_loop(const ProcessedPreset &proc_preset,
                          const AdjointParameters &adjoint_params) {

  const auto &state_init = proc_preset.state_init;
  const auto &params = proc_preset.params;
  const auto &geom = proc_preset.geom;
  const auto &sim_params = proc_preset.sim_params;
  auto u = proc_preset.u;

  const double h = sim_params.h;

  const VectorZ z_0 = prepare_z_0(state_init, u(0), params, geom);

  const int max_iter = adjoint_params.max_iter;
  const int max_backtracking_i = adjoint_params.max_backtracking_i;
  const double eps = adjoint_params.relative_gradient_tolerance;
  const int window = adjoint_params.stagnation_window;
  const double tol_J = adjoint_params.relative_cost_tolerance;

  double alpha = adjoint_params.alpha_scaling_coefficient / (h);

  Eigen::VectorXd J_history(max_iter), norm_dJ_du_history(max_iter),
      time_step_search_history(max_iter), time_adjoint_history(max_iter);

  Eigen::VectorXi simulation_counter_history(max_iter);

  double g_0{};

  DiscreteDynamicsResult sim_res;
  AdjointResult adjoint_res;

  int iter{};

  double J{};

  auto t_s_ls = std::chrono::steady_clock::now();
  auto t_e_ls = std::chrono::steady_clock::now();

  auto u_orig = u;

  int saved_iterations{};

  OptimizationStopReason stop_reason = OptimizationStopReason::max_iterations;

  for (; iter < max_iter; iter++) {

    int simulation_counter{};
    t_s_ls = std::chrono::steady_clock::now();
    if (iter >= 1) {
      u_orig = u;
      int i = 0;
      for (; i < max_backtracking_i; i++) {
        simulation_counter++;
        u -= alpha * adjoint_res.dJ_du;
        sim_res = discrete_dynamics_forward(z_0, u, h, params, geom);
        J = calculate_J(sim_res.z_history, u, h, adjoint_params);

        if (J_history(iter - 1) - J >= 0) {
          alpha *= 1.1;
          break;
        } else {
          u = u_orig;
          alpha *= 0.5;
        }
      }
      if (i == max_backtracking_i) {
        sim_res = discrete_dynamics_forward(z_0, u_orig, h, params, geom);
        stop_reason = OptimizationStopReason::max_line_search;
        break;
      }
    } else {
      simulation_counter = 1;
      sim_res = discrete_dynamics_forward(z_0, u, h, params, geom);
      J = calculate_J(sim_res.z_history, u, h, adjoint_params);
    }
    t_e_ls = std::chrono::steady_clock::now();

    auto t_s_adj = std::chrono::steady_clock::now();
    adjoint_res =
        solve_adjoint(sim_res.z_history, u, h, adjoint_params, params, geom);
    auto t_e_adj = std::chrono::steady_clock::now();

    if (iter == 0)
      g_0 = adjoint_res.dJ_du.norm();

    J_history(iter) = J;
    norm_dJ_du_history(iter) = adjoint_res.dJ_du.norm();

    time_step_search_history(iter) =
        std::chrono::duration<double>(t_e_ls - t_s_ls).count();
    time_adjoint_history(iter) =
        std::chrono::duration<double>(t_e_adj - t_s_adj).count();
    simulation_counter_history(iter) = simulation_counter;

    saved_iterations++;

    if (adjoint_res.dJ_du.norm() <= eps * g_0) {
      stop_reason = OptimizationStopReason::gradient_convergence;
      break;
    }

    if (saved_iterations - 1 >= window) {
      const double J_old = J_history(saved_iterations - window - 1);
      if (J_old - J_history(saved_iterations - 1) <= tol_J * std::abs(J_old)) {
        stop_reason = OptimizationStopReason::stagnation;
        break;
      }
    }
  }

  J_history.conservativeResize(saved_iterations);
  norm_dJ_du_history.conservativeResize(saved_iterations);
  time_step_search_history.conservativeResize(saved_iterations);
  time_adjoint_history.conservativeResize(saved_iterations);
  simulation_counter_history.conservativeResize(saved_iterations);

  auto adjoint_dynamics = DynamicsSimResult{
      .common_history{.time = sim_params.time,
                      .z_history = std::move(sim_res.z_history)},
      .u_history = u,
      .solve_time_history = std::move(sim_res.solve_time_history),
      .implicit_history{std::move(sim_res.implicit_history)}};

  return AdjointOptimizationResult{
      .dynamics_res_final{std::move(adjoint_dynamics)},
      .J_history{std::move(J_history)},
      .norm_dJ_du_history{std::move(norm_dJ_du_history)},
      .time_step_search_history{std::move(time_step_search_history)},
      .time_adjoint_history{std::move(time_adjoint_history)},
      .simulation_counter_history{std::move(simulation_counter_history)},
      .stop_reason = stop_reason};
}