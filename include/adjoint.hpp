#pragma once

#include "discrete_dynamics.hpp"
#include "dynamics.hpp"
#include "layout.hpp"
#include <Eigen/Dense>

Eigen::Vector<double, Eigen::Dynamic> calculate_functional_gradient(
    const int &N, const double &h,
    const Eigen::Matrix<double, Eigen::Dynamic, 33> &p_his);