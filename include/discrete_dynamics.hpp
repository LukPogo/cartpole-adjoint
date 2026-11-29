#pragma once

#include "layout.hpp"
#include "model.hpp"

#include <Eigen/Dense>

VectorZ newton_rhapson(const VectorZ &zi, const double force_value,
                       const double h, const ModelParameters &params,
                       const ModelGeometry &geom);

VectorZ F_vector(const VectorZ &z_prev, const VectorZ &z_next,
                 const double force_value, const double h,
                 const ModelParameters &params, const ModelGeometry &geom);

MatrixZ Fz_matrix(const VectorZ &z_next, const double h,
                  const ModelParameters &params, const ModelGeometry &geom);