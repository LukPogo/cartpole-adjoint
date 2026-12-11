#include "simulation.hpp"
#include "discrete_dynamics.hpp"
#include "dynamics.hpp"
#include "process_presets.hpp"
#include <boost/numeric/odeint.hpp>
#include <chrono>

DynamicsSimResult simulate_dynamics(const ProcessedPreset &proc_preset,
                                    const BaumgarteParameters &baum_params) {

  const auto &state_init = proc_preset.state_init;
  const auto &params = proc_preset.params;
  const auto &geom = proc_preset.geom;
  const auto &sim_params = proc_preset.sim_params;

  namespace odeint = boost::numeric::odeint;
  odeint::runge_kutta4<VectorQV, double, VectorQV, double,
                       odeint::vector_space_algebra>
      stepper;

  const double h = sim_params.h;
  const int N = sim_params.N;

  VectorQV state;
  state = state_init;

  Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> z_history(N + 1,
                                                               layout::n_z);

  z_history.row(0).segment<layout::n_qv>(layout::i_q) = state_init.transpose();

  double u_k = proc_preset.u(0);

  auto dae = solve_dae(state.tail<layout::n_v>(), state.head<layout::n_q>(),
                       u_k, baum_params, params, geom);

  z_history.row(0).segment<layout::n_a>(layout::i_a) = dae.qdd.transpose();
  z_history.row(0).segment<layout::n_lam>(layout::i_lam) = dae.lam.transpose();

  auto system = [&](const VectorQV &y, VectorQV &dydt, double /*t*/) {
    auto q_vector = y.segment<layout::n_q>(layout::i_q);
    auto qd_vector = y.segment<layout::n_v>(layout::i_v);
    dydt = state_dot(qd_vector, q_vector, u_k, baum_params, params, geom);
  };

  Eigen::VectorXd solve_time_history(N);

  for (int i = 0; i < N; i++) {
    double t = sim_params.time(i);
    u_k = proc_preset.u(i);
    auto t_s = std::chrono::steady_clock::now();
    stepper.do_step(system, state, t, h);
    auto t_e = std::chrono::steady_clock::now();
    z_history.row(i + 1).segment<layout::n_qv>(layout::i_q) = state.transpose();
    dae = solve_dae(state.tail<layout::n_v>(), state.head<layout::n_q>(), u_k,
                    baum_params, params, geom);
    z_history.row(i + 1).segment<layout::n_a>(layout::i_a) =
        dae.qdd.transpose();
    z_history.row(i + 1).segment<layout::n_lam>(layout::i_lam) =
        dae.lam.transpose();
    solve_time_history(i) = std::chrono::duration<double>(t_e - t_s).count();
  }

  return DynamicsSimResult{.common_history{.time = sim_params.time,
                                           .z_history = std::move(z_history)},
                           .u_history = proc_preset.u,
                           .solve_time_history = std::move(solve_time_history),
                           .implicit_history{}};
}

DiscreteDynamicsResult discrete_dynamics_forward(
    const VectorZ &z_0, const Eigen::Vector<double, Eigen::Dynamic> &u,
    const double h, const ModelParameters &params, const ModelGeometry &geom) {

  const int N = int(u.size());
  DiscreteDynamicsResult res{
      .z_history = Eigen::Matrix<double, Eigen::Dynamic, layout::n_z>(
          N + 1, layout::n_z),
      .solve_time_history = Eigen::VectorXd(N),
      .implicit_history{.F_norms_history =
                            Eigen::Matrix<double, Eigen::Dynamic, 4>(N, 4),
                        .iter_history = Eigen::VectorXi(N)}};

  res.z_history.row(0) = z_0.transpose();

  VectorZ z = z_0;

  for (int i = 0; i < N; i++) {
    const double u_k = u(i);
    auto t_s = std::chrono::steady_clock::now();
    StepResult solution;
    try {
      solution = solve_step(z, u_k, h, params, geom);
    } catch (const std::runtime_error &e) {
      throw std::runtime_error("step k = " + std::to_string(i) +
                               " (t = " + std::to_string((i + 1) * h) +
                               " s): " + e.what());
    }
    auto t_e = std::chrono::steady_clock::now();
    z = solution.z_next;
    res.solve_time_history(i) =
        std::chrono::duration<double>(t_e - t_s).count();
    res.z_history.row(i + 1) = z.transpose();
    res.implicit_history.F_norms_history.row(i) = solution.F_norms.transpose();
    res.implicit_history.iter_history(i) = solution.iter;
  }

  return res;
}

DynamicsSimResult
simulate_discrete_dynamics(const ProcessedPreset &proc_preset) {

  const auto &state_init = proc_preset.state_init;
  const auto &params = proc_preset.params;
  const auto &geom = proc_preset.geom;
  const auto &sim_params = proc_preset.sim_params;
  const auto &u = proc_preset.u;

  const double h = sim_params.h;

  const VectorZ z_0 = prepare_z_0(state_init, u(0), params, geom);

  auto ddres = discrete_dynamics_forward(z_0, u, h, params, geom);

  return DynamicsSimResult{
      .common_history{.time = sim_params.time,
                      .z_history = std::move(ddres.z_history)},
      .u_history = u,
      .solve_time_history = std::move(ddres.solve_time_history),
      .implicit_history{std::move(ddres.implicit_history)}};
}