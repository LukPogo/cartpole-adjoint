#pragma once

#include "layout.hpp"
#include "model.hpp"

#include <Eigen/Dense>

struct StepResult {
  VectorZ z_next;
  Eigen::Vector<double, 4> F_norms;
  int iter;
};

VectorZ prepare_z_0(const VectorQV &state_init, const double u_0,
                    const ModelParameters &params, const ModelGeometry &geom);

StepResult solve_step(const VectorZ &z_prev, const double force_value,
                      const double h, const ModelParameters &params,
                      const ModelGeometry &geom);

VectorZ step_residual(const VectorZ &z_prev, const VectorZ &z_next,
                      const double force_value, const double h,
                      const ModelParameters &params, const ModelGeometry &geom);

MatrixZ dF_dz_next(const VectorZ &z_next, const double h,
                   const ModelParameters &params, const ModelGeometry &geom);