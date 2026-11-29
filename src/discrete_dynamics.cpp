#include "discrete_dynamics.hpp"
#include "dynamics.hpp"

VectorZ F_vector(const VectorZ &z, const VectorZ &zi, const double force_value,
                 const double h, const ModelParameters &params,
                 const ModelGeometry &geom) {
  VectorZ F;
  F.setZero();
  // z1 = qi+1, z2 = vi+1, z3 = ai+1, z4 = lami+1
  auto z1 = z.segment<layout::n_q>(layout::i_q);
  auto z2 = z.segment<layout::n_v>(layout::i_v);
  auto z3 = z.segment<layout::n_a>(layout::i_a);
  auto z4 = z.segment<layout::n_lam>(layout::i_lam);

  auto z1i = zi.segment<layout::n_q>(layout::i_q);
  auto z2i = zi.segment<layout::n_v>(layout::i_v);

  auto mass = mass_matrix(params);
  auto jacobian = constraint_jacobian(z1, geom);
  auto grav_force = gravitational_forces(params);
  auto appl_force = external_force(force_value);
  auto forces = grav_force + appl_force;
  F.segment<9>(0) = mass * z3 + jacobian.transpose() * z4 - forces;
  F.segment<6>(9) = constraints(z1, geom);
  F.segment<9>(15) = z1 - z1i - h * z2;
  F.segment<9>(24) = z2 - z2i - h * z3;

  return F;
}

MatrixZ Fz_matrix(const VectorZ &z, const double h,
                  const ModelParameters &params, const ModelGeometry &geom) {
  MatrixZ Fz;
  Fz.setZero();

  auto z1 = z.segment<layout::n_q>(layout::i_q);
  auto z4 = z.segment<layout::n_lam>(layout::i_lam);

  auto fiz1Tz4z1 = dconstraint_jacobian_transposed_lambda_dq(z1, z4, geom);
  auto mass = mass_matrix(params);
  auto jacobian = constraint_jacobian(z1, geom);
  MatrixQ I9;
  I9.setIdentity();

  // F1 row
  Fz.block<9, 9>(0, 0) = fiz1Tz4z1;
  Fz.block<9, 9>(0, 18) = mass;
  Fz.block<9, 6>(0, 27) = jacobian.transpose();

  // F2 row
  Fz.block<6, 9>(9, 0) = jacobian;

  // F3 row
  Fz.block<9, 9>(15, 0) = I9;
  Fz.block<9, 9>(15, 9) = -h * I9;

  // F4 row
  Fz.block<9, 9>(24, 9) = I9;
  Fz.block<9, 9>(24, 18) = -h * I9;

  return Fz;
}

VectorZ newton_rhapson(const VectorZ &zi, const double force_value,
                       const double h, const ModelParameters &params,
                       const ModelGeometry &geom) {

  VectorZ dz, z;
  dz.setZero();
  z = zi; // initial guess equal to last iteration
  const int max_iter = 100;
  const double eps = 1e-6; // Lesser than constraint error

  auto Fz = Fz_matrix(z, h, params, geom);
  auto F = F_vector(z, zi, force_value, h, params, geom);

  for (int i = 0; i < max_iter; i++) {
    Fz = Fz_matrix(z, h, params, geom);
    F = F_vector(z, zi, force_value, h, params, geom);
    dz = Fz.partialPivLu().solve(-F);
    z += dz;
    if (dz.norm() < eps && F.norm() < eps)
      break;
  }

  return z;
}
