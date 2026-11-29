#pragma once

#include "layout.hpp"
#include "model.hpp"
#include <Eigen/Dense>

VectorQ forward_kinematics(const Eigen::Vector3d &independent_coordinates,
                           const ModelGeometry &geom);