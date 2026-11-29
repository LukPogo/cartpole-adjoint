#pragma once

#include <Eigen/Dense>

#include "dynamics.hpp"
#include "layout.hpp"
#include "model.hpp"

double total_energy(const VectorQV &state, const ModelParameters &params);
