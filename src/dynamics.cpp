#include "dynamics.hpp"

// File containing continuous dynamics solution in absolute coords, that is:
// - mass matrix
// - Jacobian matrix
// - gamma vector
// - gravitational forces
// - external forces
// - (fi_q^T lambda)_q

MatrixQ mass_matrix(const ModelParameters &params) {
  VectorQ diagonal;
  diagonal << params.m1, params.m1, params.J1, params.m2, params.m2, params.J2,
      params.m3, params.m3, params.J3;
  return diagonal.asDiagonal();
}

MatrixLam jacobian_matrix(const VectorQ &q_vector, const ModelGeometry &geom) {

  Eigen::Vector2d r0 = Eigen::Vector2d::Zero();
  double fi0 = 0;
  auto r1 = q_vector.segment<2>(layout::q::x1);
  double fi1 = q_vector(layout::q::phi1);
  // auto r2 = q_vector.segment<2>(3);
  double fi2 = q_vector(layout::q::phi2);
  // auto r3 = q_vector.segment<2>(6);
  double fi3 = q_vector(layout::q::phi3);

  const Eigen::Vector2d &n1 = geom.n_1;
  const Eigen::Vector2d &sA0 = geom.s_A0;
  const Eigen::Vector2d &sA1 = geom.s_A1;
  const Eigen::Vector2d &sA2 = geom.s_A2;
  const Eigen::Vector2d &sB2 = geom.s_B2;
  const Eigen::Vector2d &sB3 = geom.s_B3;

  Eigen::Matrix2d Omega = omega_matrix();
  Eigen::Matrix2d R0 = rotation_matrix(fi0);
  Eigen::Matrix2d R1 = rotation_matrix(fi1);
  Eigen::Matrix2d R2 = rotation_matrix(fi2);
  Eigen::Matrix2d R3 = rotation_matrix(fi3);

  Eigen::RowVector2d a1 = -(R1 * n1).transpose();

  MatrixLam fiq;
  fiq.setZero();

  const Eigen::Matrix2d I = Eigen::Matrix2d::Identity();

  // Translation joint 0 - 1
  fiq.block<1, 3>(0, 0) << -a1, a1 * Omega * (r1 - r0 - R0 * sA0);
  fiq(1, 2) = -1;

  // Revolute joint 1 - 2
  fiq.block<2, 2>(2, 0) = I;
  fiq.block<2, 1>(2, 2) = Omega * R1 * sA1;
  fiq.block<2, 2>(2, 3) = -I;
  fiq.block<2, 1>(2, 5) = -Omega * R2 * sA2;

  // Revolute joint 2 - 3
  fiq.block<2, 2>(4, 3) = I;
  fiq.block<2, 1>(4, 5) = Omega * R2 * sB2;
  fiq.block<2, 2>(4, 6) = -I;
  fiq.block<2, 1>(4, 8) = -Omega * R3 * sB3;

  return fiq;
}

VectorLam phi_constraint_vector(const VectorQ &q_vector,
                                const ModelGeometry &geom) {
  const Eigen::Vector2d r0 = Eigen::Vector2d::Zero();
  const auto &r1 = q_vector.segment<2>(layout::q::x1);
  const auto &r2 = q_vector.segment<2>(layout::q::x2);
  const auto &r3 = q_vector.segment<2>(layout::q::x3);

  const double fi0 = 0;
  const double &fi1 = q_vector(layout::q::phi1);
  const double &fi2 = q_vector(layout::q::phi2);
  const double &fi3 = q_vector(layout::q::phi3);

  const auto &n1 = geom.n_1;
  const auto &sA0 = geom.s_A0;
  const auto &sA1 = geom.s_A1;
  const auto &sA2 = geom.s_A2;
  const auto &sB2 = geom.s_B2;
  const auto &sB3 = geom.s_B3;

  const auto &R0 = rotation_matrix(fi0);
  const auto &R1 = rotation_matrix(fi1);
  const auto &R2 = rotation_matrix(fi2);
  const auto &R3 = rotation_matrix(fi3);

  VectorLam Fi;
  Fi(0) = (R1 * n1).dot(r1 + R1 * sA1 - r0 - R0 * sA0);
  Fi(1) = fi0 - fi1;
  Fi.segment<2>(2) = r1 + R1 * sA1 - r2 - R2 * sA2;
  Fi.segment<2>(4) = r2 + R2 * sB2 - r3 - R3 * sB3;

  return Fi;
}

VectorLam gamma_vector(const VectorQ &qd_vector, const VectorQ &q_vector,
                       const ModelGeometry &geom) {
  double fi2d = qd_vector(layout::q::phi2);
  double fi3d = qd_vector(layout::q::phi3);

  double fi2 = q_vector(layout::q::phi2);
  double fi3 = q_vector(layout::q::phi3);

  const auto &sA2 = geom.s_A2;
  const auto &sB2 = geom.s_B2;
  const auto &sB3 = geom.s_B3;

  VectorLam gamma;
  gamma.setZero();

  Eigen::Matrix2d R2 = rotation_matrix(fi2);
  Eigen::Matrix2d R3 = rotation_matrix(fi3);

  gamma.segment<2>(2) = -fi2d * fi2d * R2 * sA2;
  gamma.segment<2>(4) = R2 * sB2 * fi2d * fi2d - R3 * sB3 * fi3d * fi3d;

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

VectorQ external_force(const double &force_value) {
  VectorQ force;
  force.setZero();
  force(layout::q::x1) = force_value;

  return force;
}

VectorQV state_dot(const VectorQ &qd_vector, const VectorQ &q_vector,
                   const double &force_value, const bool &with_Baumgarte,
                   const ModelParameters &params, const ModelGeometry &geom) {
  VectorQV yd;
  yd.setZero();
  yd.segment<layout::n_q>(layout::i_q) = qd_vector;
  yd.segment<layout::n_v>(layout::i_v) =
      solve_dae(qd_vector, q_vector, force_value, with_Baumgarte, params, geom)
          .head<9>();

  return yd;
}

Eigen::Vector<double, 15>
solve_dae(const VectorQ &qd_vector, const VectorQ &q_vector,
          const double &force_value, const bool &with_Baumgarte,
          const ModelParameters &params, const ModelGeometry &geom) {
  const auto &M = mass_matrix(params);
  const auto &FIq = jacobian_matrix(q_vector, geom);
  const VectorQ &Q = gravitational_forces(params) + external_force(force_value);
  const auto &Gamma = gamma_vector(qd_vector, q_vector, geom);

  Eigen::Matrix<double, 15, 15> A;
  A.setZero();
  A.block<9, 9>(0, 0) = M;
  A.block<9, 6>(0, 9) = FIq.transpose();
  A.block<6, 9>(9, 0) = FIq;

  const double alfa = 5;
  const double beta = 5;

  Eigen::Vector<double, 15> b;
  if (with_Baumgarte) {
    const VectorLam Gamma_baum =
        Gamma - 2 * alfa * FIq * qd_vector -
        beta * beta * phi_constraint_vector(q_vector, geom);
    b << Q, Gamma_baum;
  } else
    b << Q, Gamma;

  return A.partialPivLu().solve(b);
}

MatrixQ jacobian_lambda_q(const VectorQ &q_vector, const VectorLam &lambda,
                          const ModelGeometry &geom) {
  MatrixQ fiqlamq;
  fiqlamq.setZero();

  auto omega = omega_matrix();
  double fi1 = q_vector(layout::q::phi1);
  double fi2 = q_vector(layout::q::phi2);
  double fi3 = q_vector(layout::q::phi3);
  auto R1 = rotation_matrix(fi1);
  auto R2 = rotation_matrix(fi2);
  auto R3 = rotation_matrix(fi3);
  auto n = geom.n_1;
  Eigen::Vector2d r0 = {0, 0};
  auto r1 = q_vector.segment<2>(layout::q::x1);
  auto sp11 = geom.s_A1;
  auto sp22 = geom.s_B2;
  auto sp12 = geom.s_A2;
  auto sp33 = geom.s_B3;
  double lambda1 = lambda(0);
  auto lambda34 = lambda.segment<2>(2);
  auto lambda56 = lambda.segment<2>(4);

  double a = -(R1 * n).dot((r1 + R1 * sp11 - r0)) *
             lambda1; // the rest is 0 ib behalf of sp11 = 0_2x1
  double b = (R2 * sp12).dot(lambda34) - (R2 * sp22).dot(lambda56);
  double c = (R3 * sp33).dot(lambda56);

  fiqlamq.block<2, 1>(0, 2) = omega * R1 * n * lambda1;
  fiqlamq.block<1, 2>(2, 0) = -(R1 * n).transpose() * omega * lambda1;
  fiqlamq(2, 2) = a;
  fiqlamq(5, 5) = b;
  fiqlamq(8, 8) = c;

  return fiqlamq;
}