#include "data.hpp"
#include "analysis.hpp"

void save_dynamics_data(HighFive::File &file, const DynamicsSimResult &res,
                        const Eigen::VectorXd &energy) {

  file.createDataSet("time", res.common_history.time);
  file.createDataSet(
      "states", res.common_history.z_history.leftCols<layout::n_qv>().eval());
  file.createDataSet("controls", res.u_history);
  file.createDataSet("energy", energy);
}

void save_phi_data(HighFive::File &file, const PhiData &data) {

  file.createDataSet("phi_pos", data.phi_pos);
  file.createDataSet("phi_vel", data.phi_vel);
  file.createDataSet("phi_acc", data.phi_acc);
}

void save_simulation(const std::filesystem::path &path,
                     const DynamicsSimResult &res,
                     const PostSimulationData &data) {
  std::filesystem::create_directories(path.parent_path());
  HighFive::File file(path.string(), HighFive::File::Truncate);

  save_dynamics_data(file, res, data.energy_data);
  save_phi_data(file, data.phi_data);
}