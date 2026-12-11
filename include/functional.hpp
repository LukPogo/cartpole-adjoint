#pragma once

#include "layout.hpp"
#include "presets.hpp"

double calculate_dl_du(const double u, const AdjointParameters &adjoint_params);

VectorZ calculate_dl_dz_next(const VectorZ &z_next,
                             const AdjointParameters &adjoint_params);
double
calculate_J(const Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> &z_history,
            const Eigen::VectorXd &u, const double h,
            const AdjointParameters &adjoint_params);

VectorZ calculate_dS_dz_N(const VectorZ &z_N,
                          const AdjointParameters &adjoint_params);