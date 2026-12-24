#include "simha2025/so3_math.hpp"
#include <algorithm>
#include <cmath>

namespace simha2025 {

Mat3 hat(const Vec3& w) {
  Mat3 W;
  W <<  0.0,  -w(2),  w(1),
        w(2),  0.0,  -w(0),
       -w(1),  w(0),  0.0;
  return W;
}

Vec3 vee(const Mat3& W) {
  return Vec3(0.5 * (W(2, 1) - W(1, 2)),
              0.5 * (W(0, 2) - W(2, 0)),
              0.5 * (W(1, 0) - W(0, 1)));
}

Mat3 expSO3(const Vec3& phi) {
  const double theta = phi.norm();
  const Mat3 K = hat(phi);
  if (theta < 1e-8) {
    // 4th-order Taylor expansion near zero rotation
    const double t2 = theta * theta;
    const double A = 1.0 - t2 / 6.0 + (t2 * t2) / 120.0;
    const double B = 0.5 - t2 / 24.0 + (t2 * t2) / 720.0;
    return Mat3::Identity() + A * K + B * (K * K);
  }
  const double A = std::sin(theta) / theta;
  const double B = (1.0 - std::cos(theta)) / (theta * theta);
  return Mat3::Identity() + A * K + B * (K * K);
}

Mat3 rotX(double rad) {
  const double c = std::cos(rad);
  const double s = std::sin(rad);
  Mat3 R;
  R << 1.0, 0.0, 0.0,
       0.0,  c,  -s,
       0.0,  s,   c;
  return R;
}

Mat3 projectSO3(const Mat3& M) {
  Eigen::JacobiSVD<Mat3> svd(M, Eigen::ComputeFullU | Eigen::ComputeFullV);
  Mat3 U = svd.matrixU();
  Mat3 V = svd.matrixV();
  Mat3 R = U * V.transpose();
  if (R.determinant() < 0.0) {
    U.col(2) *= -1.0;
    R = U * V.transpose();
  }
  return R;
}

Vec3 rotationToRPY(const Mat3& R) {
  // ZYX Tait-Bryan convention: R = Rz(yaw) * Ry(pitch) * Rx(roll)
  const double sin_pitch = std::clamp(-R(2, 0), -1.0, 1.0);
  const double pitch = std::asin(sin_pitch);
  const double roll = std::atan2(R(2, 1), R(2, 2));
  const double yaw = std::atan2(R(1, 0), R(0, 0));
  return Vec3(roll, pitch, yaw);
}

double orthogonalityError(const Mat3& R) {
  return (R.transpose() * R - Mat3::Identity()).norm();
}

} // namespace simha2025
