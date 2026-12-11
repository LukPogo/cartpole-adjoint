#include "adjoint.hpp"
#include "functional.hpp"
#include "presets.hpp"
#include "process_presets.hpp"
#include "simulation.hpp"
#include <cassert>
#include <iostream>

int test_gradient_functional() {

  const auto &scenario_discrete = simulation_scenarios::test_finite_adjoint;
  auto discrete_preset = prepare_common_preset(scenario_discrete);
  discrete_preset.u = 2 * Eigen::VectorXd::Random(discrete_preset.sim_params.N);
  const auto sim_res =
      call_proper_dynamics_simulation(scenario_discrete, discrete_preset);

  double h = discrete_preset.sim_params.h;
  double zeta = 1e-3;
  double eps = 1e-6;
  const int N = discrete_preset.sim_params.N;

  const auto u = discrete_preset.u;

  // basic 1, 1, 1 parameters in l function
  const auto adjoint_params = scenario_discrete.adjoint;

  Eigen::Vector<double, Eigen::Dynamic> dJ_du_finite(N);

  for (int i = 0; i < N; i++) {
    auto discrete_preset_plus = discrete_preset;
    auto discrete_preset_minus = discrete_preset;

    discrete_preset_plus.u(i) += zeta;
    discrete_preset_minus.u(i) -= zeta;

    const auto sim_plus = call_proper_dynamics_simulation(scenario_discrete,
                                                          discrete_preset_plus);
    const auto sim_minus = call_proper_dynamics_simulation(
        scenario_discrete, discrete_preset_minus);

    double J_finite = calculate_J(sim_plus.common_history.z_history,
                                  discrete_preset_plus.u, h, adjoint_params) -
                      calculate_J(sim_minus.common_history.z_history,
                                  discrete_preset_minus.u, h, adjoint_params);
    J_finite /= 2 * zeta;

    dJ_du_finite(i) = J_finite;
  }
  const auto dJ_du_adjoint =
      solve_adjoint(sim_res.common_history.z_history, u, h, adjoint_params,
                    discrete_preset.params, discrete_preset.geom)
          .dJ_du;

  Eigen::Vector<double, Eigen::Dynamic> E_dJ_du(N);

  E_dJ_du = dJ_du_adjoint - dJ_du_finite;

  std::cout << "max|E_dJ_du| " << E_dJ_du.cwiseAbs().maxCoeff() << std::endl;
  std::cout << "max|dJ_du_adjoint| " << dJ_du_adjoint.cwiseAbs().maxCoeff()
            << std::endl;

  std::cout << "Index 0 of function: " << dJ_du_adjoint(0)
            << "\t finite difference: " << dJ_du_finite(0) << std::endl;

  std::cout << "Index N-1 of function: " << dJ_du_adjoint(N - 1)
            << "\t finite difference: " << dJ_du_finite(N - 1) << std::endl;

  if (E_dJ_du.cwiseAbs().maxCoeff() / dJ_du_adjoint.cwiseAbs().maxCoeff() >
      eps) {
    return 1;
  }

  std::cout << "Gradient is proper" << std::endl;

  return 0;
}

int main() { return test_gradient_functional(); }