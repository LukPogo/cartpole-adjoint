#pragma once

#include "dynamics.hpp"
#include "layout.hpp"
#include "model.hpp"

#include <Eigen/Dense>
#include <cmath>
#include <optional>

struct ProcessedPreset;

struct SimulationParameters {
  double t0;
  double tk_requested;
  double h;
  int N;
  Eigen::VectorXd time;

public:
  SimulationParameters(double t0, double tk_requested, double h)
      : t0(t0), tk_requested(tk_requested), h(h),
        N(static_cast<int>(std::ceil((tk_requested - t0) / h - 1e-6))),
        time(Eigen::VectorXd::LinSpaced(N + 1, t0, t0 + N * h)) {}
};

struct CommonNodalSimResult {
  Eigen::VectorXd time;
  Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> z_history;
};

struct ImplicitSpecificResult {
  Eigen::Matrix<double, Eigen::Dynamic, 4> F_norms_history;
  Eigen::VectorXi iter_history;
};

struct DiscreteDynamicsResult {
  Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> z_history;
  Eigen::VectorXd solve_time_history;
  ImplicitSpecificResult implicit_history;
};

struct DynamicsSimResult {
  CommonNodalSimResult common_history;
  Eigen::VectorXd u_history;
  Eigen::VectorXd solve_time_history;
  std::optional<ImplicitSpecificResult> implicit_history;
};

DynamicsSimResult simulate_dynamics(const ProcessedPreset &proc_preset,
                                    const BaumgarteParameters &baum_params);

DynamicsSimResult
simulate_discrete_dynamics(const ProcessedPreset &proc_preset);

DiscreteDynamicsResult discrete_dynamics_forward(
    const VectorZ &z_0, const Eigen::Vector<double, Eigen::Dynamic> &u,
    const double h, const ModelParameters &params, const ModelGeometry &geom);