#pragma once

#include "dynamics.hpp"
#include "layout.hpp"
#include "model.hpp"

#include <Eigen/Dense>
#include <boost/numeric/odeint.hpp>
#include <cmath>

struct SimulationParameters {
  const double t0;
  const double tk_requested;
  const double h;
  const BaumgarteParameters baum_params;
  const int N;
  Eigen::VectorXd time;

public:
  SimulationParameters(double t0, double tk_requested, double h,
                       BaumgarteParameters baum_params)
      : t0(t0), tk_requested(tk_requested), h(h), baum_params(baum_params),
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

DynamicsSimResult simulate_dynamics(const VectorQV &state_init,
                                    const ModelParameters &params,
                                    const ModelGeometry &geom,
                                    const SimulationParameters &sim_params);

DynamicsSimResult simulate_discrete_dynamics(
    const VectorQV &state_init, const ModelParameters &params,
    const ModelGeometry &geom, const SimulationParameters &sim_params);

DiscreteDynamicsResult discrete_dynamics_forward(
    const VectorZ &z_0, const Eigen::Vector<double, Eigen::Dynamic> &u,
    const double h, const ModelParameters &params, const ModelGeometry &geom);