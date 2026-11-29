#pragma once

#include <Eigen/Core>

namespace layout {
constexpr int n_q = 9;
constexpr int n_v = n_q;
constexpr int n_a = n_v;
constexpr int n_lam = 6;

constexpr int i_q = 0;
constexpr int i_v = i_q + n_q;
constexpr int i_a = i_v + n_v;
constexpr int i_lam = i_a + n_a;

constexpr int n_z = i_lam + n_lam;
constexpr int n_qv = n_q + n_v;

namespace q {
constexpr int x1 = 0;
constexpr int y1 = 1;
constexpr int phi1 = 2;
constexpr int x2 = 3;
constexpr int y2 = 4;
constexpr int phi2 = 5;
constexpr int x3 = 6;
constexpr int y3 = 7;
constexpr int phi3 = 8;

} // namespace q

} // namespace layout

using VectorZ = Eigen::Vector<double, layout::n_z>;
using MatrixZ = Eigen::Matrix<double, layout::n_z, layout::n_z>;
using VectorQV = Eigen::Vector<double, layout::n_qv>;
using VectorQ = Eigen::Vector<double, layout::n_q>;
using MatrixQ = Eigen::Matrix<double, layout::n_q, layout::n_q>;
using VectorLam = Eigen::Vector<double, layout::n_lam>;
using MatrixLam = Eigen::Matrix<double, layout::n_lam, layout::n_q>;
