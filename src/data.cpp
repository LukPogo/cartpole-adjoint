#include "data.hpp"
#include "analysis.hpp"
#include "optimization.hpp"
#include "presets.hpp"
#include <filesystem>
#include <stdexcept>

#include <highfive/eigen.hpp>
#include <highfive/highfive.hpp>

void save_dynamics_data(HighFive::File &file, const DynamicsSimResult &res,
                        const Eigen::VectorXd &energy) {

  file.createDataSet("time", res.common_history.time);
  file.createDataSet("z", res.common_history.z_history);
  file.createDataSet("u", res.u_history);
  file.createDataSet("energy", energy);
  if (res.implicit_history) {
    file.createDataSet("F_norms", res.implicit_history->F_norms_history);
    file.createDataSet("iter", res.implicit_history->iter_history);
  }
}

void save_phi_data(HighFive::File &file, const PhiData &data) {

  file.createDataSet("phi_pos", data.phi_pos);
  file.createDataSet("phi_vel", data.phi_vel);
  file.createDataSet("phi_acc", data.phi_acc);
}

std::filesystem::path output_path(const Scenario &scenario) {
  return std::filesystem::path(OUTPUT_DIR) / (scenario.name + ".h5");
}

void save_metadata(HighFive::File &file, const Scenario &scenario) {
  file.createAttribute("name", scenario.name);
  file.createAttribute("analysis",
                       analysis_to_string(scenario.sim_type.option));
  file.createAttribute("solver_type",
                       solver_type_to_string(scenario.sim_type.solver_type));
  file.createAttribute("theta_init", scenario.theta_init);
  file.createAttribute("t0", scenario.sim_time.t0);
  file.createAttribute("tk", scenario.sim_time.tk);
  file.createAttribute("h", scenario.sim_time.h);

  file.createAttribute("force_value", scenario.force_value);

  switch (scenario.sim_type.solver_type) {
  case SolverType::rk4:
    file.createAttribute("baumgarte_enabled", scenario.baumgarte.enabled);
    if (scenario.baumgarte.enabled) {
      file.createAttribute("baumgarte_alpha", scenario.baumgarte.alpha);
      file.createAttribute("baumgarte_beta", scenario.baumgarte.beta);
    }
    break;
  case SolverType::implicit_euler:
    break;
  case SolverType::newmark:
    break;
  }

  switch (scenario.sim_type.option) {
  case Analysis::adjoint:
    file.createAttribute("alpha_scaling_coefficient",
                         scenario.adjoint.alpha_scaling_coefficient);
    file.createAttribute("b_phi2", scenario.adjoint.b_phi2);
    file.createAttribute("b_phi3", scenario.adjoint.b_phi3);
    file.createAttribute("b_u", scenario.adjoint.b_u);
    file.createAttribute("bt_x1", scenario.adjoint.bt_x1);
    file.createAttribute("bt_v1", scenario.adjoint.bt_v1);
    file.createAttribute("bt_v2", scenario.adjoint.bt_v2);
    file.createAttribute("bt_v3", scenario.adjoint.bt_v3);
    file.createAttribute("bt_phi2", scenario.adjoint.bt_phi2);
    file.createAttribute("bt_phi3", scenario.adjoint.bt_phi3);
    file.createAttribute("max_iter", scenario.adjoint.max_iter);
    file.createAttribute("stagnation_window",
                         scenario.adjoint.stagnation_window);
    file.createAttribute("relative_cost_tolerance",
                         scenario.adjoint.relative_cost_tolerance);
    file.createAttribute("max_backtracking_i",
                         scenario.adjoint.max_backtracking_i);
    file.createAttribute("relative_gradient_tolerance",
                         scenario.adjoint.relative_gradient_tolerance);
    return;
  case Analysis::dynamics:
    return;
  case Analysis::mpc:
    return;
  }
}

void save_simulation(const Scenario &scenario, const DynamicsSimResult &res,
                     const PostSimulationData &data) {

  if (scenario.name.empty()) {
    throw std::invalid_argument("scenario name is empty");
  }

  const auto path = output_path(scenario);

  std::filesystem::create_directories(path.parent_path());
  HighFive::File file(path.string(), HighFive::File::Truncate);

  file.createDataSet("solve_time", res.solve_time_history);
  save_dynamics_data(file, res, data.energy_data);
  save_phi_data(file, data.phi_data);
  save_metadata(file, scenario);
}

void save_adjoint(const Scenario &adjoint_scenario,
                  const AdjointOptimizationResult &adjoint_res,
                  const PostSimulationData &data) {

  if (adjoint_scenario.name.empty()) {
    throw std::invalid_argument("scenario name is empty");
  }

  const auto path = output_path(adjoint_scenario);

  std::filesystem::create_directories(path.parent_path());
  HighFive::File file(path.string(), HighFive::File::Truncate);

  file.createDataSet("solve_time",
                     adjoint_res.dynamics_res_final.solve_time_history);
  file.createDataSet("time_step_search", adjoint_res.time_step_search_history);
  file.createDataSet("simulation_counter",
                     adjoint_res.simulation_counter_history);
  file.createDataSet("time_adjoint", adjoint_res.time_adjoint_history);
  file.createDataSet("J", adjoint_res.J_history);
  file.createDataSet("norm_dJ_du", adjoint_res.norm_dJ_du_history);
  file.createAttribute("stop_reason",
                       stop_reason_to_string(adjoint_res.stop_reason));

  save_dynamics_data(file, adjoint_res.dynamics_res_final, data.energy_data);
  save_phi_data(file, data.phi_data);
  save_metadata(file, adjoint_scenario);
}