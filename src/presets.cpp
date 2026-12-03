#include "presets.hpp"
#include <stdexcept>

std::string analysis_to_string(const Analysis &analysis) {
  switch (analysis) {
  case Analysis::dynamics:
    return "dynamics";
  case Analysis::adjoint:
    return "adjoint";
  case Analysis::mpc:
    return "mpc";
  }
  throw std::logic_error("improper analysis type provided");
}

std::string solver_type_to_string(const SolverType &solver_type) {
  switch (solver_type) {
  case SolverType::rk4:
    return "rk4";
  case SolverType::implicit_euler:
    return "implicit_euler";
  case SolverType::newmark:
    return "newmark";
  }
  throw std::logic_error("improper solver type provided");
}