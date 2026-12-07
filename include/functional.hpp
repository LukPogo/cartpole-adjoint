#pragma once

#include "layout.hpp"

VectorZ calculate_dl_dz_next(const VectorZ &z_next);
double
calculate_J(const Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> &z_history,
            const double h);