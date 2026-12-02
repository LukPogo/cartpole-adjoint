#include "analysis.hpp"
#include "data.hpp"
#include "presets.hpp"
#include "process_presets.hpp"
#include "simulation.hpp"
#include <Eigen/Dense>

int main() {

  const auto &scenario = simulation_scenarios::basic;
  const auto continuous_preset = prepare_common_preset(scenario);
  auto sim_res = call_proper_dynamics_simulation(scenario, continuous_preset);
  auto post_sim_data = calculate_post_simulation_data(
      sim_res, continuous_preset.params, continuous_preset.geom);
  save_simulation("../data/continuous/dynamics.h5", sim_res, post_sim_data);

  const auto &scenario_discrete = simulation_scenarios::basic_discrete;
  const auto discrete_preset = prepare_common_preset(scenario_discrete);
  sim_res = call_proper_dynamics_simulation(scenario_discrete, discrete_preset);
  post_sim_data = calculate_post_simulation_data(
      sim_res, discrete_preset.params, discrete_preset.geom);
  save_simulation("../data/discrete/dynamics.h5", sim_res, post_sim_data);

  return 0;
}