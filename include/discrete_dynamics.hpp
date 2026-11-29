#pragma once

#include "dynamics.hpp"
#include "layout.hpp"

#include <Eigen/Dense>

VectorZ newton_rhapson(const VectorZ &zi, const double &force_value,
                       const double &h, const ModelParameters &params,
                       const ModelGeometry &geom);

VectorZ F_vector(const VectorZ &z, const VectorZ &zi, const double &force_value,
                 const double &h, const ModelParameters &params,
                 const ModelGeometry &geom);

MatrixZ Fz_matrix(const VectorZ &z, const double &h,
                  const ModelParameters &params, const ModelGeometry &geom);