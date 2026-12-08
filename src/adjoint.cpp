#include "adjoint.hpp"
#include "discrete_dynamics.hpp"
#include "functional.hpp"
#include "layout.hpp"
#include "presets.hpp"

VectorZ solve_adjoint_multiplier(const VectorZ &z_next, const VectorZ &p_next,
                                 const double h,
                                 const AdjointParameters &adjoint_params,
                                 const ModelParameters &params,
                                 const ModelGeometry &geom) {
  const auto A = calculate_A_k(z_next, h, params, geom);
  const auto B_next = calculate_B_k();
  const auto dl_dz_next = calculate_dl_dz_next(z_next, adjoint_params);

  VectorZ p = A.transpose().partialPivLu().solve(-h * dl_dz_next -
                                                 B_next.transpose() * p_next);

  return p;
}

AdjointResult solve_adjoint(
    const Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> &z_history,
    const Eigen::VectorXd &u, const double h,
    const AdjointParameters &adjoint_params, const ModelParameters &params,
    const ModelGeometry &geom) {

  const int N = z_history.rows() - 1;

  Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> p_history(N, layout::n_z);
  Eigen::Vector<double, Eigen::Dynamic> dJ_du(N);

  const auto C = calculate_C_k();

  // p_N = 0 and S = 0
  for (int k = N - 1; k >= 0; k--) {
    const VectorZ p_next = (k == N - 1)
                               ? VectorZ::Zero()
                               : VectorZ(p_history.row(k + 1).transpose());

    const VectorZ z_next = z_history.row(k + 1).transpose();
    const VectorZ p = solve_adjoint_multiplier(z_next, p_next, h,
                                               adjoint_params, params, geom);
    const double dJ_du_k = h * calculate_dl_du(u(k), adjoint_params) + C.dot(p);

    p_history.row(k) = p.transpose();
    dJ_du(k) = dJ_du_k;
  }

  return AdjointResult{.p_history{std::move(p_history)},
                       .dJ_du{std::move(dJ_du)}};
}