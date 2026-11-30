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

DynamicsSimResult simulate_dynamics(const VectorQV &state_init,
                                    const ModelParameters &params,
                                    const ModelGeometry &geom,
                                    const SimulationParameters &sim_params);

DynamicsSimResult simulate_discrete_dynamics(
    const VectorQV &state_init, const ModelParameters &params,
    const ModelGeometry &geom, const SimulationParameters &sim_params);