#pragma once

#include "layout.hpp"
#include "model.hpp"
#include <Eigen/Dense>

struct AdjointResult {
  Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> p_history;
  Eigen::Vector<double, Eigen::Dynamic> dJ_du;
};

AdjointResult solve_adjoint(
    const Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> &z_history,
    const double h, const ModelParameters &params, const ModelGeometry &geom);