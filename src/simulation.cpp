#include "simulation.hpp"
#include "discrete_dynamics.hpp"
#include "dynamics.hpp"
#include "energy.hpp"

DynamicsSimResult simulate_dynamics(const VectorQV &state_init,
                                    const ModelParameters &params,
                                    const ModelGeometry &geom,
                                    const SimulationParameters &sim_params) {
  namespace odeint = boost::numeric::odeint;
  odeint::runge_kutta4<VectorQV, double, VectorQV, double,
                       odeint::vector_space_algebra>
      stepper;
  // Simulation parameters should be given as an input

  const double h = sim_params.h;
  const int N = sim_params.N;
  const BaumgarteParameters baum_params = sim_params.baum_params;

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

  double const_force = 2;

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

DynamicsSimResult simulate_discrete_dynamics(
    const VectorQV &state_init, const ModelParameters &params,
    const ModelGeometry &geom, const SimulationParameters &sim_params) {

  const double h = sim_params.h;
  const int N = sim_params.N;

  auto time = sim_params.time;

  Eigen::Matrix<double, Eigen::Dynamic, layout::n_qv> state_history(
      N + 1, layout::n_qv);
  Eigen::Vector<double, Eigen::Dynamic> energy_history(N + 1);
  Eigen::Vector<double, Eigen::Dynamic> control_history(N);

  Eigen::Matrix<double, Eigen::Dynamic, layout::n_a> qdd_history(N + 1,
                                                                 layout::n_a);

  state_history.row(0) = state_init.transpose();

  energy_history(0) = total_energy(state_init, params);

  // Force = input should be given as a function argument in time or as Vector
  double const_force = 2;

  const auto dae_step_0 =
      solve_dae(state_init.segment<layout::n_v>(layout::i_v),
                state_init.segment<layout::n_q>(layout::i_q), const_force,
                BaumgarteParameters{}, params, geom);

  qdd_history.row(0) = dae_step_0.qdd.transpose();

  VectorZ z_init;
  z_init.segment<layout::n_qv>(layout::i_q) = state_init;
  z_init.segment<layout::n_a + layout::n_lam>(layout::i_a) << dae_step_0.qdd,
      dae_step_0.lam;

  VectorZ z;
  z = z_init;

  for (int i = 0; i < N; i++) {
    z = solve_step(z, const_force, h, params, geom).z_next;
    state_history.row(i + 1) = z.head<layout::n_qv>().transpose();
    energy_history(i + 1) = total_energy(z.head<layout::n_qv>(), params);
    qdd_history.row(i + 1) = z.segment<layout::n_a>(layout::i_a).transpose();
    control_history(i) = const_force;
  }
  return DynamicsSimResult{time, state_history, control_history, qdd_history,
                           energy_history};
}