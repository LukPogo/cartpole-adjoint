#include "discrete_dynamics.hpp"
#include "dynamics.hpp"
#include "layout.hpp"
#include "model.hpp"
#include <sstream>
#include <stdexcept>

VectorZ prepare_z_0(const VectorQV &state_init, const double u_0,
                    const ModelParameters &params, const ModelGeometry &geom) {
  const auto dae_step_0 =
      solve_dae(state_init.segment<layout::n_v>(layout::i_v),
                state_init.segment<layout::n_q>(layout::i_q), u_0,
                BaumgarteParameters{}, params, geom);

  VectorZ z_0;
  z_0.segment<layout::n_qv>(layout::i_q) = state_init;
  z_0.segment<layout::n_a + layout::n_lam>(layout::i_a) << dae_step_0.qdd,
      dae_step_0.lam;

  return z_0;
}

VectorZ step_residual(const VectorZ &z_prev, const VectorZ &z_next,
                      const double u, const double h,
                      const ModelParameters &params,
                      const ModelGeometry &geom) {
  VectorZ F;
  F.setZero();

  const auto q_next = z_next.segment<layout::n_q>(layout::i_q);
  const auto v_next = z_next.segment<layout::n_v>(layout::i_v);
  const auto a_next = z_next.segment<layout::n_a>(layout::i_a);
  const auto lam_next = z_next.segment<layout::n_lam>(layout::i_lam);

  const auto q_prev = z_prev.segment<layout::n_q>(layout::i_q);
  const auto v_prev = z_prev.segment<layout::n_v>(layout::i_v);

  const auto M = mass_matrix(params);
  const auto Phi_q = constraint_jacobian(q_next, geom);
  const auto Q_g = gravitational_forces(params);
  const auto Q_e = external_force(u);
  const VectorQ Q = Q_g + Q_e;
  F.segment<layout::n_q>(layout::i_q) = q_next - q_prev - h * v_next;
  F.segment<layout::n_v>(layout::i_v) = v_next - v_prev - h * a_next;
  F.segment<layout::n_a>(layout::i_a) =
      M * a_next + Phi_q.transpose() * lam_next - Q;
  F.segment<layout::n_lam>(layout::i_lam) = constraints(q_next, geom);

  return F;
}

MatrixZ dF_dz_next(const VectorZ &z_next, const double h,
                   const ModelParameters &params, const ModelGeometry &geom) {
  MatrixZ A;
  A.setZero();

  const auto q_next = z_next.segment<layout::n_q>(layout::i_q);
  const auto lam_next = z_next.segment<layout::n_lam>(layout::i_lam);

  const auto K =
      dconstraint_jacobian_transposed_lambda_dq(q_next, lam_next, geom);
  const auto M = mass_matrix(params);
  const auto Phi_q = constraint_jacobian(q_next, geom);
  const MatrixQ I = MatrixQ::Identity();

  // Fq row
  A.block<layout::n_q, layout::n_q>(layout::i_q, layout::i_q) = I;
  A.block<layout::n_q, layout::n_v>(layout::i_q, layout::i_v) = -h * I;

  // Fv row
  A.block<layout::n_v, layout::n_v>(layout::i_v, layout::i_v) = I;
  A.block<layout::n_v, layout::n_a>(layout::i_v, layout::i_a) = -h * I;

  // Fa row
  A.block<layout::n_a, layout::n_q>(layout::i_a, layout::i_q) = K;
  A.block<layout::n_a, layout::n_a>(layout::i_a, layout::i_a) = M;
  A.block<layout::n_a, layout::n_lam>(layout::i_a, layout::i_lam) =
      Phi_q.transpose();

  // Flam row
  A.block<layout::n_lam, layout::n_q>(layout::i_lam, layout::i_q) = Phi_q;

  return A;
}

Eigen::Vector<double, 4> qvalam_norm(const VectorZ &F) {
  Eigen::Vector<double, 4> blocks;
  blocks(0) = F.segment<layout::n_q>(layout::i_q).norm();
  blocks(1) = F.segment<layout::n_v>(layout::i_v).norm();
  blocks(2) = F.segment<layout::n_a>(layout::i_a).norm();
  blocks(3) = F.segment<layout::n_lam>(layout::i_lam).norm();
  return blocks;
}

StepResult solve_step(const VectorZ &z_prev, const double u, const double h,
                      const ModelParameters &params,
                      const ModelGeometry &geom) {

  VectorZ dz, z_next;
  dz.setZero();
  z_next = z_prev;
  const int max_iter = 100;
  const double eps = 1e-6;

  VectorZ F;
  int iter;

  for (iter = 0; iter < max_iter; iter++) {
    F = step_residual(z_prev, z_next, u, h, params, geom);
    if (dz.norm() < eps * (1.0 + z_next.norm()) && F.norm() < eps)
      break;
    const auto A = dF_dz_next(z_next, h, params, geom);
    dz = A.partialPivLu().solve(-F);
    z_next += dz;
  }
  if (iter >= max_iter) {
    std::ostringstream msg;
    msg << "maximum iteration exceeded, q, v, a, lam norms: "
        << qvalam_norm(F).transpose() << "\n  |dz| = " << dz.norm()
        << "  |z_next| = " << z_next.norm() << "  max|q| = "
        << z_next.segment<layout::n_q>(layout::i_q).cwiseAbs().maxCoeff()
        << "  max|v| = "
        << z_next.segment<layout::n_v>(layout::i_v).cwiseAbs().maxCoeff()
        << "  max|lam| = "
        << z_next.segment<layout::n_lam>(layout::i_lam).cwiseAbs().maxCoeff();
    throw std::runtime_error(msg.str());
  }

  return StepResult{.z_next = z_next, .F_norms = qvalam_norm(F), .iter = iter};
}

// dFk_dz_next
MatrixZ calculate_A_k(const VectorZ &z_next, const double h,
                      const ModelParameters &params,
                      const ModelGeometry &geom) {
  return dF_dz_next(z_next, h, params, geom);
}

MatrixZ calculate_B_k() {
  MatrixZ B_k = MatrixZ::Zero();
  B_k.block<layout::n_q, layout::n_q>(layout::i_q, layout::i_q) =
      -MatrixQ::Identity();
  B_k.block<layout::n_v, layout::n_v>(layout::i_v, layout::i_v) =
      -MatrixQ::Identity();

  return B_k;
}

VectorQ calculate_Q_u() {
  VectorQ Q_u = VectorQ::Zero();
  Q_u(layout::q::x1) = 1;
  return Q_u;
}

VectorZ calculate_C_k() {
  VectorZ C_k = VectorZ::Zero();
  C_k.segment<layout::n_a>(layout::i_a) = -calculate_Q_u();

  return C_k;
}