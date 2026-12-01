#pragma once

#include "dynamics.hpp"
#include "layout.hpp"
#include "model.hpp"

#include <Eigen/Dense>
#include <boost/numeric/odeint.hpp>
#include <cmath>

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

struct DynamicsSimResult {
  Eigen::VectorXd time;
  Eigen::MatrixXd states;
  Eigen::VectorXd controls;
  Eigen::MatrixXd qdd_his;
  Eigen::VectorXd energy;
};

struct DiscreteDynamicsResult {
  Eigen::Matrix<double, Eigen::Dynamic, layout::n_z> z_history;
  Eigen::Matrix<double, Eigen::Dynamic, 4> F_norms_history;
  Eigen::VectorXi iter_history;
};

DynamicsSimResult simulate_dynamics(const ProcessedPreset &proc_preset,
                                    const BaumgarteParameters &baum_params);

DynamicsSimResult
simulate_discrete_dynamics(const ProcessedPreset &proc_preset);

DiscreteDynamicsResult discrete_dynamics_forward(
    const VectorZ &z_0, const Eigen::Vector<double, Eigen::Dynamic> &u,
    const double h, const ModelParameters &params, const ModelGeometry &geom);