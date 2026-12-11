#include "optimization.hpp"
#include "adjoint.hpp"
#include "discrete_dynamics.hpp"
#include "functional.hpp"
#include "simulation.hpp"
#include <iostream>

#include <chrono>

double calculate_borwein_alpha(const Eigen::VectorXd &u,
                               const Eigen::VectorXd &u_prev,
                               const Eigen::VectorXd &g,
                               const Eigen::VectorXd &g_prev,
                               const double alpha_prev) {
  auto du = u - u_prev;
  auto dg = g - g_prev;

  if (du.dot(dg) <= 0)
    return alpha_prev;

  return (du.dot(du)) / (du.dot(dg));
  // return (dg.dot(dg)) / (dg.dot(dg));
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
  const double eps = adjoint_params.relative_gradient_tolerance;
  double alpha = adjoint_params.alpha_scaling_coefficient / (h);

  Eigen::VectorXd J_history(max_iter), norm_dJ_du_history(max_iter),
      time_simulation_history(max_iter), time_adjoint_history(max_iter);

  double g_0{};

  DiscreteDynamicsResult sim_res;
  AdjointResult adjoint_res;

  auto g_prev = adjoint_res.dJ_du;
  auto g = adjoint_res.dJ_du;

  int iter{};

  double J{};

  auto t_s_sim = std::chrono::steady_clock::now();
  auto t_e_sim = std::chrono::steady_clock::now();

  auto u_orig = u;

  for (; iter < max_iter; iter++) {

    if (iter >= 1)

    if (iter >= 1) {
      u_orig = u;
      for (int i = 0; i < 50; i++) {
        u -= alpha * adjoint_res.dJ_du;
        t_s_sim = std::chrono::steady_clock::now();
        sim_res = discrete_dynamics_forward(z_0, u, h, params, geom);
        t_e_sim = std::chrono::steady_clock::now();
        J = calculate_J(sim_res.z_history, u, h, adjoint_params);

        if (J_history(iter - 1) - J >= 0) {
          alpha *= 1.1;
          break;
        } else {
          u = u_orig;
          alpha *= 0.5;
        }
      }
    } else {
      t_s_sim = std::chrono::steady_clock::now();
      sim_res = discrete_dynamics_forward(z_0, u, h, params, geom);
      t_e_sim = std::chrono::steady_clock::now();
      J = calculate_J(sim_res.z_history, u, h, adjoint_params);
    }

    g_prev = adjoint_res.dJ_du;

    auto t_s_adj = std::chrono::steady_clock::now();
    adjoint_res =
        solve_adjoint(sim_res.z_history, u, h, adjoint_params, params, geom);
    auto t_e_adj = std::chrono::steady_clock::now();

    g = adjoint_res.dJ_du;

    if (iter == 0)
      g_0 = adjoint_res.dJ_du.norm();

    J_history(iter) = J;
    norm_dJ_du_history(iter) = adjoint_res.dJ_du.norm();

    // if (iter >= 1 && norm_dJ_du_history(iter) / g_0 <= 5e-2)
    //   alpha = calculate_borwein_alpha(u, u_orig, g, g_prev, alpha);
    const int window = adjoint_params.stagnation_window;
    const double tol_J = adjoint_params.relative_cost_tolerance;

    if (iter >= window) {
      const double J_old = J_history(iter - window);
      if (J_old - J_history(iter) <= tol_J * std::abs(J_old)) {
        J_history.conservativeResize(iter + 1);
        norm_dJ_du_history.conservativeResize(iter + 1);
        time_simulation_history.conservativeResize(iter + 1);
        time_adjoint_history.conservativeResize(iter + 1);
        break;
      }
    }
    time_simulation_history(iter) =
        std::chrono::duration<double>(t_e_sim - t_s_sim).count();
    time_adjoint_history(iter) =
        std::chrono::duration<double>(t_e_adj - t_s_adj).count();

    if (adjoint_res.dJ_du.norm() <= eps * g_0) {
      J_history.conservativeResize(iter + 1);
      norm_dJ_du_history.conservativeResize(iter + 1);
      time_simulation_history.conservativeResize(iter + 1);
      time_adjoint_history.conservativeResize(iter + 1);
      break;
    }
  }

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
      .time_simulation_history{std::move(time_simulation_history)},
      .time_adjoint_history{std::move(time_adjoint_history)}};
}