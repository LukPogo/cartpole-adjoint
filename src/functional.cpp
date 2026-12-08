#include "functional.hpp"
#include <Eigen/Dense>
#include <numbers>

double calculate_dl_du(const double u,
                       const AdjointParameters &adjoint_params) {
  const double b_u = adjoint_params.b_u;

  return b_u * u;
}

VectorZ calculate_dl_dz_next(const VectorZ &z_next,
                             const AdjointParameters &adjoint_params) {
  const double b_phi2 = adjoint_params.b_phi2;
  const double b_phi3 = adjoint_params.b_phi3;
  VectorQ dl_dq_next = VectorQ::Zero();
  dl_dq_next(layout::q::phi2) =
      b_phi2 * (z_next(layout::i_q + layout::q::phi2) - std::numbers::pi / 2);
  dl_dq_next(layout::q::phi3) =
      b_phi3 * (z_next(layout::i_q + layout::q::phi3) - std::numbers::pi / 2);
  VectorZ dl_dz_next = VectorZ::Zero();
  dl_dz_next.segment<layout::n_q>(layout::i_q) = dl_dq_next;

  return dl_dz_next;
}

double calculate_l(const VectorZ &z, const double u,
                   const AdjointParameters &adjoint_params) {

  const double b_phi2 = adjoint_params.b_phi2;
  const double b_phi3 = adjoint_params.b_phi3;
  const double b_u = adjoint_params.b_u;

  const double phi2 = z(layout::i_q + layout::q::phi2);
  const double phi3 = z(layout::i_q + layout::q::phi3);

  return b_phi2 * 0.5 * (phi2 - std::numbers::pi / 2) *
             (phi2 - std::numbers::pi / 2) +
         b_phi3 * 0.5 * (phi3 - std::numbers::pi / 2) *
             (phi3 - std::numbers::pi / 2) +
         b_u * 0.5 * u * u;
}

double
calculate_J(const Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> &z_history,
            const Eigen::VectorXd &u, const double h,
            const AdjointParameters &adjoint_params) {
  const int N = z_history.rows() - 1;
  Eigen::Vector<double, Eigen::Dynamic> J(N);

  for (int i = 1; i <= N; i++) {
    J(i - 1) =
        calculate_l(z_history.row(i).transpose(), u(i - 1), adjoint_params);
  }

  return h * J.sum();
}