#pragma once

#include <Eigen/Dense>

#include "layout.hpp"
#include "model.hpp"

double total_energy(const VectorQV &state, const ModelParameters &params);
