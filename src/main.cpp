#include "analysis.hpp"
#include "data.hpp"
#include "kinematics.hpp"
#include "layout.hpp"
#include "model.hpp"
#include "presets.hpp"
#include "simulation.hpp"
#include <Eigen/Dense>

int main() {

  const auto &scenario = simulation_scenarios::basic;

  VectorQV state_vector;
  state_vector.setZero();

  const ModelParameters params = initialize_parameters();
  const ModelGeometry geom = model_geometry(params);

  auto theta_init = scenario.in_coords.independent_init;
  // Eigen::Vector3d theta_init = {0, 0, 0};
  // Eigen::Vector3d theta_init = {0, -std::numbers::pi / 3, -std::numbers::pi /
  // 6}; Eigen::Vector3d theta_init = {0, -std::numbers::pi / 6,
  // std::numbers::pi / 6};
  auto q_init = forward_kinematics(theta_init, geom);
  state_vector.segment<layout::n_q>(layout::i_q) = q_init;

  auto t0 = scenario.sim_time.t0;
  auto tk = scenario.sim_time.tk;
  auto h = scenario.sim_time.h;
  auto with_Baumgarte = scenario.baumgarte.enabled;

  auto sim_params = SimulationParameters(t0, tk, h, with_Baumgarte);

  auto sim_res = simulate_dynamics(state_vector, params, geom, sim_params);
  auto phi_data = calculate_phi_data(sim_res, geom);

  save_simulation("../data/continuous/dynamics.h5", sim_res, phi_data);

  sim_res = simulate_discrete_dynamics(state_vector, params, geom, sim_params);
  phi_data = calculate_phi_data(sim_res, geom);

  save_simulation("../data/discrete/dynamics.h5", sim_res, phi_data);

  return 0;
}