#include "functional.hpp"
#include "layout.hpp"
#include <Eigen/Dense>
#include <numbers>

VectorZ calculate_dl_dz_next(const VectorZ &z_next) {
  VectorQ dl_dq_next = VectorQ::Zero();
  dl_dq_next(layout::q::phi2) =
      z_next(layout::i_q + layout::q::phi2) - std::numbers::pi / 2;
  dl_dq_next(layout::q::phi3) =
      z_next(layout::i_q + layout::q::phi3) - std::numbers::pi / 2;
  VectorZ dl_dz_next = VectorZ::Zero();
  dl_dz_next.segment<layout::n_q>(layout::i_q) = dl_dq_next;

  return dl_dz_next;
}

double calculate_l(const VectorZ &z) {
  const double phi2 = z(layout::i_q + layout::q::phi2);
  const double phi3 = z(layout::i_q + layout::q::phi3);

  return 0.5 * (phi2 - std::numbers::pi / 2) * (phi2 - std::numbers::pi / 2) +
         0.5 * (phi3 - std::numbers::pi / 2) * (phi3 - std::numbers::pi / 2);
}

double
calculate_J(const Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> &z_history,
            const double h) {
  const int N = z_history.rows() - 1;
  Eigen::Vector<double, Eigen::Dynamic> J(N);

  for (int i = 1; i <= N; i++) {
    J(i - 1) = calculate_l(z_history.row(i).transpose());
  }

  return h * J.sum();
}