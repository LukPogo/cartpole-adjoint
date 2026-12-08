#pragma once

#include "layout.hpp"
#include "model.hpp"
#include "presets.hpp"
#include <Eigen/Dense>

struct AdjointResult {
  Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> p_history;
  Eigen::Vector<double, Eigen::Dynamic> dJ_du;
};

AdjointResult solve_adjoint(
    const Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> &z_history,
    const Eigen::VectorXd &u, const double h,
    const AdjointParameters &adjoint_params, const ModelParameters &params,
    const ModelGeometry &geom);