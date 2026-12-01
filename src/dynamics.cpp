#include "dynamics.hpp"
#include "helpers.hpp"
#include "process_presets.hpp"

MatrixQ mass_matrix(const ModelParameters &params) {
  VectorQ M_diagonal;
  M_diagonal << params.m1, params.m1, params.J1, params.m2, params.m2,
      params.J2, params.m3, params.m3, params.J3;
  return M_diagonal.asDiagonal();
}

MatrixLam constraint_jacobian(const VectorQ &q, const ModelGeometry &geom) {

  const Eigen::Vector2d r0 = Eigen::Vector2d::Zero();
  const double phi0 = 0;
  const auto r1 = q.segment<2>(layout::q::x1);
  const double phi1 = q(layout::q::phi1);
  const double phi2 = q(layout::q::phi2);
  const double phi3 = q(layout::q::phi3);

  const auto n1 = geom.n_1;
  const auto sA0 = geom.s_A0;
  const auto sA1 = geom.s_A1;
  const auto sA2 = geom.s_A2;
  const auto sB2 = geom.s_B2;
  const auto sB3 = geom.s_B3;

  const auto Omega = omega_matrix();
  const auto R0 = rotation_matrix(phi0);
  const auto R1 = rotation_matrix(phi1);
  const auto R2 = rotation_matrix(phi2);
  const auto R3 = rotation_matrix(phi3);

  const Eigen::RowVector2d a1 = -(R1 * n1).transpose();

  MatrixLam Phi_q;
  Phi_q.setZero();

  const Eigen::Matrix2d I = Eigen::Matrix2d::Identity();

  // Translation joint 0 - 1
  Phi_q.block<1, 3>(0, 0) << -a1, a1 * Omega * (r1 - r0 - R0 * sA0);
  Phi_q(1, 2) = -1;

  // Revolute joint 1 - 2
  Phi_q.block<2, 2>(2, 0) = I;
  Phi_q.block<2, 1>(2, 2) = Omega * R1 * sA1;
  Phi_q.block<2, 2>(2, 3) = -I;
  Phi_q.block<2, 1>(2, 5) = -Omega * R2 * sA2;

  // Revolute joint 2 - 3
  Phi_q.block<2, 2>(4, 3) = I;
  Phi_q.block<2, 1>(4, 5) = Omega * R2 * sB2;
  Phi_q.block<2, 2>(4, 6) = -I;
  Phi_q.block<2, 1>(4, 8) = -Omega * R3 * sB3;

  return Phi_q;
}

VectorLam constraints(const VectorQ &q, const ModelGeometry &geom) {
  const Eigen::Vector2d r0 = Eigen::Vector2d::Zero();
  const auto r1 = q.segment<2>(layout::q::x1);
  const auto r2 = q.segment<2>(layout::q::x2);
  const auto r3 = q.segment<2>(layout::q::x3);

  const double phi0 = 0;
  const double phi1 = q(layout::q::phi1);
  const double phi2 = q(layout::q::phi2);
  const double phi3 = q(layout::q::phi3);

  const auto n1 = geom.n_1;
  const auto sA0 = geom.s_A0;
  const auto sA1 = geom.s_A1;
  const auto sA2 = geom.s_A2;
  const auto sB2 = geom.s_B2;
  const auto sB3 = geom.s_B3;

  const auto R0 = rotation_matrix(phi0);
  const auto R1 = rotation_matrix(phi1);
  const auto R2 = rotation_matrix(phi2);
  const auto R3 = rotation_matrix(phi3);

  VectorLam Phi;
  Phi(0) = (R1 * n1).dot(r1 + R1 * sA1 - r0 - R0 * sA0);
  Phi(1) = phi0 - phi1;
  Phi.segment<2>(2) = r1 + R1 * sA1 - r2 - R2 * sA2;
  Phi.segment<2>(4) = r2 + R2 * sB2 - r3 - R3 * sB3;

  return Phi;
}

VectorLam acceleration_constraint_rhs(const VectorQ &qd, const VectorQ &q,
                                      const ModelGeometry &geom) {
  const double phi2d = qd(layout::q::phi2);
  const double phi3d = qd(layout::q::phi3);

  const double phi2 = q(layout::q::phi2);
  const double phi3 = q(layout::q::phi3);

  const auto sA2 = geom.s_A2;
  const auto sB2 = geom.s_B2;
  const auto sB3 = geom.s_B3;

  VectorLam gamma;
  gamma.setZero();

  const auto R2 = rotation_matrix(phi2);
  const auto R3 = rotation_matrix(phi3);

  gamma.segment<2>(2) = -phi2d * phi2d * R2 * sA2;
  gamma.segment<2>(4) = R2 * sB2 * phi2d * phi2d - R3 * sB3 * phi3d * phi3d;

  return gamma;
}

VectorQ gravitational_forces(const ModelParameters &params) {
  VectorQ grav;
  grav.setZero();

  double m1 = params.m1;
  double m2 = params.m2;
  double m3 = params.m3;
  double g = params.g;

  grav(layout::q::y1) = -m1 * g;
  grav(layout::q::y2) = -m2 * g;
  grav(layout::q::y3) = -m3 * g;

  return grav;
}

VectorQ external_force(const double force_value) {
  VectorQ force;
  force.setZero();
  force(layout::q::x1) = force_value;

  return force;
}

VectorQV state_dot(const VectorQ &qd, const VectorQ &q,
                   const double force_value,
                   const BaumgarteParameters &baum_params,
                   const ModelParameters &params, const ModelGeometry &geom) {
  VectorQV yd;
  yd.segment<layout::n_q>(layout::i_q) = qd;
  yd.segment<layout::n_v>(layout::i_v) =
      solve_dae(qd, q, force_value, baum_params, params, geom).qdd;

  return yd;
}

DAEResult solve_dae(const VectorQ &qd, const VectorQ &q,
                    const double force_value,
                    const BaumgarteParameters &baum_params,
                    const ModelParameters &params, const ModelGeometry &geom) {
  const auto M = mass_matrix(params);
  const auto Phi_q = constraint_jacobian(q, geom);
  const VectorQ Q = gravitational_forces(params) + external_force(force_value);
  const auto Gamma = acceleration_constraint_rhs(qd, q, geom);

  Eigen::Matrix<double, 15, 15> A;
  A.setZero();
  A.block<9, 9>(0, 0) = M;
  A.block<9, 6>(0, 9) = Phi_q.transpose();
  A.block<6, 9>(9, 0) = Phi_q;

  Eigen::Vector<double, 15> b;
  if (baum_params.enabled) {
    const double alpha = baum_params.alpha;
    const double beta = baum_params.beta;
    const VectorLam Gamma_baum =
        Gamma - 2 * alpha * Phi_q * qd - beta * beta * constraints(q, geom);
    b << Q, Gamma_baum;
  } else
    b << Q, Gamma;

  Eigen::Vector<double, 15> qdd_lam = A.partialPivLu().solve(b);

  return DAEResult{.qdd = qdd_lam.segment<9>(0), .lam = qdd_lam.segment<6>(9)};
}

// K = d(Phi_q^T lam)/dq at fixed lam
MatrixQ dconstraint_jacobian_transposed_lambda_dq(const VectorQ &q,
                                                  const VectorLam &lam,
                                                  const ModelGeometry &geom) {
  MatrixQ K;
  K.setZero();

  const auto Omega = omega_matrix();
  const double phi1 = q(layout::q::phi1);
  const double phi2 = q(layout::q::phi2);
  const double phi3 = q(layout::q::phi3);
  const auto R1 = rotation_matrix(phi1);
  const auto R2 = rotation_matrix(phi2);
  const auto R3 = rotation_matrix(phi3);
  const auto n1 = geom.n_1;
  const Eigen::Vector2d r0 = Eigen::Vector2d::Zero();
  const auto r1 = q.segment<2>(layout::q::x1);
  const auto sA1 = geom.s_A1;
  const auto sB2 = geom.s_B2;
  const auto sA2 = geom.s_A2;
  const auto sB3 = geom.s_B3;
  const double lam_trans_01_n = lam(0);
  const auto lam_rev_12 = lam.segment<2>(2);
  const auto lam_rev_23 = lam.segment<2>(4);

  const double a = -(R1 * n1).dot((r1 + R1 * sA1 - r0)) *
                   lam_trans_01_n; // True for s_A1 = 0 and s_A0 = 0
  const double b = (R2 * sA2).dot(lam_rev_12) - (R2 * sB2).dot(lam_rev_23);
  const double c = (R3 * sB3).dot(lam_rev_23);

  K.block<2, 1>(0, 2) = Omega * R1 * n1 * lam_trans_01_n;
  K.block<1, 2>(2, 0) = -(R1 * n1).transpose() * Omega * lam_trans_01_n;
  K(2, 2) = a;
  K(5, 5) = b;
  K(8, 8) = c;

  return K;
}