#include "analysis.hpp"
#include "data.hpp"
#include "model.hpp"
#include "presets.hpp"
#include "process_presets.hpp"
#include "simulation.hpp"
#include <Eigen/Dense>

int main() {

  const auto &scenario = simulation_scenarios::basic;

  auto params = initialize_parameters();
  auto geom = model_geometry(params);

  // Eigen::Vector3d theta_init = {0, 0, 0};
  // Eigen::Vector3d theta_init = {0, -std::numbers::pi / 3, -std::numbers::pi /
  // 6}; Eigen::Vector3d theta_init = {0, -std::numbers::pi / 6,
  // std::numbers::pi / 6};

  auto sim_res = call_proper_dynamics_simulation(scenario);
  auto phi_data = calculate_phi_data(sim_res, geom);
  save_simulation("../data/continuous/dynamics.h5", sim_res, phi_data);

  const auto &scenario_discrete = simulation_scenarios::basic_discrete;
  sim_res = call_proper_dynamics_simulation(scenario_discrete);
  phi_data = calculate_phi_data(sim_res, geom);
  save_simulation("../data/discrete/dynamics.h5", sim_res, phi_data);

  return 0;
}