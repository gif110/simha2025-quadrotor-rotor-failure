#include "simha2025/control_allocator.hpp"
#include <algorithm>
#include <cmath>

namespace simha2025 {

ControlAllocator::ControlAllocator(const QuadrotorParams& params)
    : params_(params), d_(params.moment_arm()) {}

AllocationResult ControlAllocator::allocateFourRotors(double f_cmd, const Vec3& M_cmd) const {
  const double inv_d = 1.0 / d_;
  const double inv_cd = 1.0 / params_.drag_coeff;
  const double f = std::max(0.0, f_cmd);

  Vec4 T_raw;
  T_raw(0) = 0.25 * (f + M_cmd(0) * inv_d + M_cmd(1) * inv_d + M_cmd(2) * inv_cd);
  T_raw(1) = 0.25 * (f - M_cmd(0) * inv_d + M_cmd(1) * inv_d - M_cmd(2) * inv_cd);
  T_raw(2) = 0.25 * (f - M_cmd(0) * inv_d - M_cmd(1) * inv_d + M_cmd(2) * inv_cd);
  T_raw(3) = 0.25 * (f + M_cmd(0) * inv_d - M_cmd(1) * inv_d - M_cmd(2) * inv_cd);

  AllocationResult res;
  for (int i = 0; i < 4; ++i) {
    const double clamped = std::clamp(T_raw(i), 0.0, params_.max_rotor_thrust);
    if (std::abs(clamped - T_raw(i)) > 1e-9) {
      res.saturated = true;
    }
    res.thrusts(i) = clamped;
  }
  thrustsToWrench(res.thrusts, false, res.f_actual, res.M_actual);
  return res;
}

AllocationResult ControlAllocator::allocateThreeRotors(double f_cmd,
                                                       double M1_cmd,
                                                       double M2_cmd) const {
  // Inverse of Eq. (4) with T4 === 0:
  //   f  = T1 + T2 + T3
  //   M1 = d * (T1 - T2 - T3)
  //   M2 = d * (T1 + T2 - T3)
  const double inv_d = 1.0 / d_;
  const double f = std::max(0.0, f_cmd);
  const double M1 = std::clamp(M1_cmd, -params_.max_torque, params_.max_torque);
  const double M2 = std::clamp(M2_cmd, -params_.max_torque, params_.max_torque);

  Vec3 T_raw;
  T_raw(0) = 0.5 * (f + M1 * inv_d);
  T_raw(1) = 0.5 * (-M1 * inv_d + M2 * inv_d);
  T_raw(2) = 0.5 * (f - M2 * inv_d);

  const double Tmax = params_.max_rotor_thrust;
  const bool feasible = (T_raw(0) >= 0.0 && T_raw(0) <= Tmax &&
                         T_raw(1) >= 0.0 && T_raw(1) <= Tmax &&
                         T_raw(2) >= 0.0 && T_raw(2) <= Tmax);

  AllocationResult res;
  if (feasible) {
    res.thrusts = Vec4(T_raw(0), T_raw(1), T_raw(2), 0.0);
    res.saturated = false;
  } else {
    // Torque-prioritized strictly convex box-constrained QP on [0, T_max]^3:
    //   min_{T in [0, T_max]^3}  w_f*(f(T)-f)^2 + w_M*((M1(T)-M1)^2 + (M2(T)-M2)^2)
    // Prioritizing attitude torques prevents opposite-axis torque distortion during
    // inverted flips and high-spin saturation while keeping thrust non-negative.
    Mat3 A;
    A << 1.0,  1.0,  1.0,
          d_,  -d_,  -d_,
          d_,   d_,  -d_;
    const Vec3 b(f, M1, M2);
    // Higher weight on roll/pitch torques (scaled by 1/d^2 to match force units)
    const double wf = 1.0;
    const double wM = 200.0 * inv_d * inv_d;
    const Vec3 w_diag(wf, wM, wM);
    const Mat3 H = A.transpose() * w_diag.asDiagonal() * A;
    const Vec3 g = A.transpose() * w_diag.asDiagonal() * b;

    Vec3 T = T_raw.cwiseMax(0.0).cwiseMin(Tmax);
    // Projected Gauss-Seidel (coordinate descent) on 3x3 SPD box QP
    for (int iter = 0; iter < 40; ++iter) {
      double max_delta = 0.0;
      for (int i = 0; i < 3; ++i) {
        const double r = g(i) - (H.row(i).dot(T) - H(i, i) * T(i));
        const double t_new = std::clamp(r / H(i, i), 0.0, Tmax);
        max_delta = std::max(max_delta, std::abs(t_new - T(i)));
        T(i) = t_new;
      }
      if (max_delta < 1e-11) break;
    }
    res.thrusts = Vec4(T(0), T(1), T(2), 0.0);
    res.saturated = true;
  }

  thrustsToWrench(res.thrusts, true, res.f_actual, res.M_actual);
  return res;
}

void ControlAllocator::thrustsToWrench(const Vec4& thrusts, bool rotor4_failed,
                                       double& f_out, Vec3& M_out) const {
  const double T1 = std::max(0.0, thrusts(0));
  const double T2 = std::max(0.0, thrusts(1));
  const double T3 = std::max(0.0, thrusts(2));
  const double T4 = rotor4_failed ? 0.0 : std::max(0.0, thrusts(3));

  f_out = T1 + T2 + T3 + T4;
  M_out(0) = d_ * (T1 - T2 - T3 + T4);
  M_out(1) = d_ * (T1 + T2 - T3 - T4);
  M_out(2) = params_.drag_coeff * (T1 - T2 + T3 - T4);
}

Vec4 ControlAllocator::thrustsToRotorSpeeds(const Vec4& thrusts) const {
  Vec4 w;
  for (int i = 0; i < 4; ++i) {
    w(i) = std::sqrt(std::max(0.0, thrusts(i)) / params_.lift_coeff);
  }
  return w;
}

} // namespace simha2025
