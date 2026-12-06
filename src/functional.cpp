#include "functional.hpp"
#include "layout.hpp"
#include <Eigen/Dense>
#include <numbers>

VectorZ calculate_dl_dz_next(const VectorZ &z_next) {
  VectorQ dl_dq_next = VectorQ::Zero();
  dl_dq_next(layout::q::phi2) =
      z_next(layout::i_q + layout::q::phi2) - std::numbers::pi / 2;
  dl_dq_next(layout::q::phi3) =
      z_next(layout::i_q + layout::q::phi3) - std::numbers::pi / 2;
  VectorZ dl_dz_next = VectorZ::Zero();
  dl_dz_next.segment<layout::n_q>(layout::i_q) = dl_dq_next;

  return dl_dz_next;
}