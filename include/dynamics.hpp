#pragma once

#include <Eigen/Dense>

#include "helpers.hpp"
#include "layout.hpp"
#include "model.hpp"

MatrixQ mass_matrix(const ModelParameters &params);
Eigen::Vector<double, 15>
solve_dae(const VectorQ &qd_vector, const VectorQ &q_vector,
          const double &force_value, const bool &with_Baumgarte,
          const ModelParameters &params, const ModelGeometry &geom);
VectorQV state_dot(const VectorQ &qd_vector, const VectorQ &q_vector,
                   const double &force_value, const bool &with_Baumgarte,
                   const ModelParameters &params, const ModelGeometry &geom);
VectorLam phi_constraint_vector(const VectorQ &q_vector,
                                const ModelGeometry &geom);
MatrixLam jacobian_matrix(const VectorQ &q_vector, const ModelGeometry &geom);

VectorLam gamma_vector(const VectorQ &qd_vector, const VectorQ &q_vector,
                       const ModelGeometry &geom);

MatrixQ jacobian_lambda_q(const VectorQ &q_vector, const VectorLam &lambda,
                          const ModelGeometry &geom);
VectorQ external_force(const double &force_value);
VectorQ gravitational_forces(const ModelParameters &params);