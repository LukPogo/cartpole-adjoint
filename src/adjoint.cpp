#include "adjoint.hpp"
#include "discrete_dynamics.hpp"

// What does adjoint need in order to function

using Matrix33d = Eigen::Matrix<double, 33, 33>;
using Matrix9d = Eigen::Matrix<double, 9, 9>;
using Vector33d = Eigen::Vector<double, 33>;

Matrix33d return_dFizi() {
  Matrix33d dFiqi;
  dFiqi.setZero();

  Matrix9d I9;
  I9.setIdentity();

  // 0 - 8; 9 - 14; 15 - 23; 24 - 32;
  dFiqi.block<9, 9>(15, 0) = -I9;
  dFiqi.block<9, 9>(24, 9) = -I9;

  return dFiqi;
}

Vector33d return_dFidui() {
  Vector33d dFidui;
  dFidui.setZero();
  return dFidui;
}

Matrix33d return_dFi_1dzi(const Vector33d &z, const double &h,
                          const ModelParameters &params,
                          const ModelGeometry &geom) {

  Matrix33d dFi_1dzi = dF_dz_next(z, h, params, geom);

  return dFi_1dzi;
}

Vector33d return_dlidzi(const Vector33d &z, const double &a, const double &b) {
  Vector33d dlidzi;
  dlidzi.setZero();
  Eigen::Vector<double, 9> dlidz1;
  dlidz1.setZero();
  auto fi2 = z(5);
  auto fi3 = z(8);
  dlidz1(5) = 2 * a * (fi2 - std::numbers::pi);
  dlidz1(8) = 2 * b * (fi3 - std::numbers::pi);
  dlidzi.segment<9>(0) = dlidz1;
  return dlidzi;
}

Vector33d calculate_pi_1(const Vector33d &zi, const double &etai,
                         const Vector33d &pi, const double &h,
                         const ModelParameters &params,
                         const ModelGeometry &geom) {

  auto dFidzi = return_dFizi();
  const double a = 2, b = 3;
  auto dlidzi = return_dlidzi(zi, a, b);
  auto rhs = -dFidzi.transpose() * pi - etai * dlidzi;
  auto dFi_1dzi = return_dFi_1dzi(zi, h, params, geom);
  Vector33d pi_1;
  pi_1 = dFi_1dzi.transpose().partialPivLu().solve(rhs);

  return pi_1;
}

Eigen::Matrix<double, Eigen::Dynamic, 33> calculate_adjoint_values(
    const int &N, Eigen::Matrix<double, Eigen::Dynamic, 33> &z_his,
    const double &h, const ModelParameters &params, const ModelGeometry &geom) {
  Eigen::Matrix<double, Eigen::Dynamic, 33> p_his(N, 33);
  p_his.setZero();

  Vector33d pi, pi_1, zi;
  pi.setZero();

  double etai = 0;

  for (int i = N; i > 0; i--) {
    i == N ? etai = 0 : etai = h;
    zi = z_his.row(i);
    pi_1 = calculate_pi_1(zi, etai, pi, h, params, geom);
    pi = pi_1;
    p_his.row(i - 1) = pi;
  }
  return p_his;
}

Vector33d return_dFi_1dui() {
  Vector33d dFi_1dui;
  dFi_1dui.setZero();
  VectorQ dQdui;
  dQdui.setZero();
  dQdui(0) = -1;
  dFi_1dui.segment<9>(0) = dQdui;
  return dFi_1dui;
}

Eigen::Vector<double, Eigen::Dynamic> calculate_functional_gradient(
    const int &N, const double &h,
    const Eigen::Matrix<double, Eigen::Dynamic, 33> &p_his) {
  double eta = h;
  Eigen::Vector<double, Eigen::Dynamic> J_grad(N);

  auto dFi_1dui = return_dFi_1dui();
  auto dFidui = return_dFidui();
  J_grad(0) = eta * 0 + p_his.row(0) * dFidui;
  for (int i = 1; i < N; i++) {
    auto pi = p_his.row(i);
    auto pi_1 = p_his.row(i - 1);
    J_grad(i) = eta * 0 + pi * dFidui + pi_1 * dFi_1dui;
  }
  J_grad(N) = p_his.row(N) * dFi_1dui;
  return J_grad;
}