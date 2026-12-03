#include "kinematics.hpp"
#include "helpers.hpp"

VectorQ forward_kinematics(const Eigen::Vector3d &theta,
                           const ModelGeometry &geom) {
  VectorQ q;

  double x1 = theta(0);
  double phi2 = theta(1);
  double phi3 = theta(2);

  const auto R2 = rotation_matrix(phi2);
  const auto R3 = rotation_matrix(phi3);

  Eigen::Vector2d r1 = {x1, 0};
  Eigen::Vector2d r2 = r1 + R2 * (-geom.s_A2);
  Eigen::Vector2d r3 = r2 + R2 * geom.s_B2 + R3 * (-geom.s_B3);

  q << r1, 0, r2, phi2, r3, phi3;
  return q;
}