#include "process_presets.hpp"
#include "kinematics.hpp"
#include "simulation.hpp"
#include <stdexcept>

ProcessedPreset prepare_common_preset(const Scenario &scenario) {
  ProcessedPreset common_preset{
      .sim_params = SimulationParameters(
          scenario.sim_time.t0, scenario.sim_time.tk, scenario.sim_time.h)};

  common_preset.params = initialize_parameters();
  common_preset.geom = model_geometry(common_preset.params);

  const auto in_coords = scenario.in_coords.independent_init;
  const auto q_init = forward_kinematics(in_coords, common_preset.geom);

  common_preset.state_init.setZero();
  common_preset.state_init.segment<layout::n_q>(layout::i_q) = q_init;

  common_preset.u.setConstant(common_preset.sim_params.N,
                              scenario.input.const_force);

  return common_preset;
}

DynamicsSimResult
call_proper_dynamics_simulation(const Scenario &scenario,
                                const ProcessedPreset &common_preset) {

  switch (scenario.sim_type.solver_type) {
  case SolverType::rk4:
    return simulate_dynamics(common_preset, scenario.baumgarte);

  case SolverType::implicit_euler:
    return simulate_discrete_dynamics(common_preset);

  case SolverType::newmark:
    throw std::invalid_argument("Newmark scheme is not implemented yet");
  }
  throw std::logic_error("unknown SolverType value");
}