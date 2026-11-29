#pragma once

#include <Eigen/Dense>

#include "layout.hpp"
#include "model.hpp"

struct BaumgarteParameters {
  bool enabled = false;
  double alpha = 0;
  double beta = 0;
};

struct DAEResult {
  VectorQ qdd;
  VectorLam lam;
};

MatrixQ mass_matrix(const ModelParameters &params);
DAEResult solve_dae(const VectorQ &qd, const VectorQ &q,
                    const double force_value,
                    const BaumgarteParameters &baum_params,
                    const ModelParameters &params, const ModelGeometry &geom);
VectorQV state_dot(const VectorQ &qd, const VectorQ &q,
                   const double force_value,
                   const BaumgarteParameters &baum_params,
                   const ModelParameters &params, const ModelGeometry &geom);
VectorLam constraints(const VectorQ &q, const ModelGeometry &geom);
MatrixLam constraint_jacobian(const VectorQ &q, const ModelGeometry &geom);

VectorLam acceleration_constraint_rhs(const VectorQ &qd, const VectorQ &q,
                                      const ModelGeometry &geom);

MatrixQ dconstraint_jacobian_transposed_lambda_dq(const VectorQ &q,
                                                  const VectorLam &lam,
                                                  const ModelGeometry &geom);
VectorQ external_force(const double force_value);
VectorQ gravitational_forces(const ModelParameters &params);