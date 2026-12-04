#include "data.hpp"
#include "analysis.hpp"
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
    return;
  case SolverType::implicit_euler:
    return;
  case SolverType::newmark:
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