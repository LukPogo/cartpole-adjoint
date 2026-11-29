#include "analysis.hpp"
#include "dynamics.hpp"

PhiData calculate_phi_data(const DynamicsSimResult &sim,
                           const ModelGeometry &geom) {
  auto states = sim.states;
  auto qdd_history = sim.qdd_his;

  const int N = states.rows();
  Eigen::Vector<double, Eigen::Dynamic> phi_pos(N);
  Eigen::Vector<double, Eigen::Dynamic> phi_vel(N);
  Eigen::Vector<double, Eigen::Dynamic> phi_acc(N);

  for (int i = 0; i < N; i++) {
    auto state = states(i, Eigen::all).transpose();
    auto q_vector = state.segment<layout::n_q>(layout::i_q);
    auto qd_vector = state.segment<layout::n_v>(layout::i_v);
    auto qdd_vector = qdd_history.row(i).transpose();
    auto phi_vector = constraints(q_vector, geom);
    phi_pos(i) = phi_vector.norm();
    auto phi_q = constraint_jacobian(q_vector, geom);
    phi_vel(i) = (phi_q * qd_vector).norm();
    auto gamma = acceleration_constraint_rhs(qd_vector, q_vector, geom);
    phi_acc(i) = (phi_q * qdd_vector - gamma).norm();
  }

  return PhiData{phi_pos, phi_vel, phi_acc};
}