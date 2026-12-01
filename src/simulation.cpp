#include "simulation.hpp"
#include "analysis.hpp"
#include "discrete_dynamics.hpp"
#include "dynamics.hpp"
#include "energy.hpp"
#include "process_presets.hpp"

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

  auto time = sim_params.time;

  VectorQV state;
  state = state_init;

  Eigen::Matrix<double, Eigen::Dynamic, layout::n_qv> state_history(
      N + 1, layout::n_qv);
  Eigen::Vector<double, Eigen::Dynamic> energy_history(N + 1);
  Eigen::Vector<double, Eigen::Dynamic> control_history(N);

  Eigen::Matrix<double, Eigen::Dynamic, layout::n_v> qdd_history(N + 1,
                                                                 layout::n_v);

  state_history.row(0) = state_init.transpose();

  energy_history(0) = total_energy(state, params);

  double const_force = proc_preset.u(0);

  qdd_history.row(0) =
      state_dot(state.tail<layout::n_v>(), state.head<layout::n_q>(),
                const_force, baum_params, params, geom)
          .tail<layout::n_v>()
          .transpose();
  auto system = [&](const VectorQV &y, VectorQV &dydt, double t) {
    auto q_vector = y.segment<layout::n_q>(layout::i_q);
    auto qd_vector = y.segment<layout::n_v>(layout::i_v);
    dydt =
        state_dot(qd_vector, q_vector, const_force, baum_params, params, geom);
  };

  for (int i = 0; i < N; i++) {
    double t = time(i);
    stepper.do_step(system, state, t, h);
    state_history.row(i + 1) = state.transpose();
    energy_history(i + 1) = total_energy(state, params);
    auto dydt = state_dot(state.tail<layout::n_v>(), state.head<layout::n_q>(),
                          const_force, baum_params, params, geom);
    qdd_history.row(i + 1) = dydt.tail<layout::n_v>().transpose();
    control_history(i) = const_force;
  }

  return DynamicsSimResult{time, state_history, control_history, qdd_history,
                           energy_history};
}

DiscreteDynamicsResult discrete_dynamics_forward(
    const VectorZ &z_0, const Eigen::Vector<double, Eigen::Dynamic> &u,
    const double h, const ModelParameters &params, const ModelGeometry &geom) {

  const int N = int(u.size());
  DiscreteDynamicsResult res{
      .z_history = Eigen::Matrix<double, Eigen::Dynamic, layout::n_z>(
          N + 1, layout::n_z),
      .F_norms_history = Eigen::Matrix<double, Eigen::Dynamic, 4>(N, 4),
      .iter_history = Eigen::VectorXi(N)};

  res.z_history.row(0) = z_0.transpose();

  VectorZ z = z_0;

  for (int i = 0; i < N; i++) {
    const double force_value = u(i);
    const StepResult solution = solve_step(z, force_value, h, params, geom);
    z = solution.z_next;
    res.z_history.row(i + 1) = z.transpose();
    res.F_norms_history.row(i) = solution.F_norms.transpose();
    res.iter_history(i) = solution.iter;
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

  auto time = sim_params.time;

  const VectorZ z_0 = prepare_z_0(state_init, u(0), params, geom);

  const auto ddres = discrete_dynamics_forward(z_0, u, h, params, geom);

  return process_discrete_solution(ddres, time, u, params);
}