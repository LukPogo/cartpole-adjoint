#include "optimization.hpp"
#include "adjoint.hpp"
#include "discrete_dynamics.hpp"
#include "functional.hpp"
#include "simulation.hpp"

#include <chrono>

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
  const double alpha =
      adjoint_params.alpha_scaling_coefficient / (h * adjoint_params.b_u);

  Eigen::VectorXd J_history(max_iter), norm_dJ_du_history(max_iter),
      time_simulation_history(max_iter), time_adjoint_history(max_iter);

  double g_0{};

  DiscreteDynamicsResult sim_res;
  AdjointResult adjoint_res;

  int iter{};

  for (; iter < max_iter; iter++) {
    if (iter >= 1)
      u -= alpha * adjoint_res.dJ_du;
    auto t_s_sim = std::chrono::steady_clock::now();
    sim_res = discrete_dynamics_forward(z_0, u, h, params, geom);
    auto t_e_sim = std::chrono::steady_clock::now();
    auto t_s_adj = std::chrono::steady_clock::now();
    adjoint_res =
        solve_adjoint(sim_res.z_history, u, h, adjoint_params, params, geom);
    auto t_e_adj = std::chrono::steady_clock::now();

    if (iter == 0)
      g_0 = adjoint_res.dJ_du.norm();

    J_history(iter) = calculate_J(sim_res.z_history, u, h, adjoint_params);
    norm_dJ_du_history(iter) = adjoint_res.dJ_du.norm();
    time_simulation_history(iter) =
        std::chrono::duration<double>(t_e_sim - t_s_sim).count();
    time_adjoint_history(iter) =
        std::chrono::duration<double>(t_e_adj - t_s_adj).count();

    if (adjoint_res.dJ_du.norm() <= eps * g_0) {
      J_history.conservativeResize(iter);
      norm_dJ_du_history.conservativeResize(iter);
      time_simulation_history.conservativeResize(iter);
      time_adjoint_history.conservativeResize(iter);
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