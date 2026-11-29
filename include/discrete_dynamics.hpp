#pragma once

#include "layout.hpp"
#include "model.hpp"

#include <Eigen/Dense>

struct NRResult {
  VectorZ z_next;
  Eigen::Vector<double, 4> F_norms;
  int iter;
};

NRResult newton_rhapson(const VectorZ &z_prev, const double force_value,
                        const double h, const ModelParameters &params,
                        const ModelGeometry &geom);

VectorZ F_vector(const VectorZ &z_prev, const VectorZ &z_next,
                 const double force_value, const double h,
                 const ModelParameters &params, const ModelGeometry &geom);

MatrixZ Fz_matrix(const VectorZ &z_next, const double h,
                  const ModelParameters &params, const ModelGeometry &geom);