#include "analysis.hpp"
#include "data.hpp"
#include "optimization.hpp"
#include "presets.hpp"
#include "process_presets.hpp"

#include "simulation.hpp"
#include <iostream>

int main() {

  //   const auto &scenario = simulation_scenarios::basic_rk4;
  //   const auto continuous_preset = prepare_common_preset(scenario);
  //   auto sim_res = call_proper_dynamics_simulation(scenario,
  //   continuous_preset); auto post_sim_data = calculate_post_simulation_data(
  //       sim_res, continuous_preset.params, continuous_preset.geom);
  //   save_simulation(scenario, sim_res, post_sim_data);

  //   const auto &scenario_discrete =
  //   simulation_scenarios::basic_implicit_euler; const auto discrete_preset =
  //   prepare_common_preset(scenario_discrete); sim_res =
  //   call_proper_dynamics_simulation(scenario_discrete, discrete_preset);
  //   post_sim_data = calculate_post_simulation_data(
  //       sim_res, discrete_preset.params, discrete_preset.geom);
  //   save_simulation(scenario_discrete, sim_res, post_sim_data);

  const auto &adjoint_scenario = simulation_scenarios::adjoint_implicit_euler;
  const auto adjoint_preset = prepare_common_preset(adjoint_scenario);
  auto adjoint_res =
      adjoint_optimization_loop(adjoint_preset, adjoint_scenario.adjoint);
  const auto post_adj_sim_data = calculate_post_simulation_data(
      adjoint_res.dynamics_res_final, adjoint_preset.params,
      adjoint_preset.geom);
  save_adjoint(adjoint_scenario, adjoint_res, post_adj_sim_data);

  return 0;
}