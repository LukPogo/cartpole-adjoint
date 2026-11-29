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
  F.segment<layout::n_q>(layout::i_q) = z1 - z1i - h * z2;
  F.segment<layout::n_v>(layout::i_v) = z2 - z2i - h * z3;
  F.segment<layout::n_a>(layout::i_a) =
      mass * z3 + jacobian.transpose() * z4 - forces;
  F.segment<layout::n_lam>(layout::i_lam) = constraints(z1, geom);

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

  // Fq row
  Fz.block<layout::n_q, layout::n_q>(layout::i_q, layout::i_q) = I9;
  Fz.block<layout::n_q, layout::n_v>(layout::i_q, layout::i_v) = -h * I9;

  // Fv row
  Fz.block<layout::n_v, layout::n_v>(layout::i_v, layout::i_v) = I9;
  Fz.block<layout::n_v, layout::n_a>(layout::i_v, layout::i_a) = -h * I9;

  // Fa row
  Fz.block<layout::n_a, layout::n_q>(layout::i_a, layout::i_q) = fiz1Tz4z1;
  Fz.block<layout::n_a, layout::n_a>(layout::i_a, layout::i_a) = mass;
  Fz.block<layout::n_a, layout::n_lam>(layout::i_a, layout::i_lam) =
      jacobian.transpose();

  // Flam row
  Fz.block<layout::n_lam, layout::n_q>(layout::i_lam, layout::i_q) = jacobian;

  return Fz;
}

VectorZ newton_rhapson(const VectorZ &zi, const double force_value,
                       const double h, const ModelParameters &params,
                       const ModelGeometry &geom) {

  VectorZ dz, z;
  dz.setZero();
  z = zi;
  const int max_iter = 100;
  const double eps = 1e-6;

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
