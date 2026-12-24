#pragma once

#include "simha2025/types.hpp"

namespace simha2025 {

struct AllocationResult {
  Vec4 thrusts = Vec4::Zero(); // Individual rotor thrusts [T1, T2, T3, T4] [N]
  double f_actual = 0.0;       // Achieved total thrust [N]
  Vec3 M_actual = Vec3::Zero();// Achieved body torques [M1, M2, M3] [Nm]
  bool saturated = false;      // True if any active rotor hit [0, T_max]
};

class ControlAllocator {
 public:
  explicit ControlAllocator(const QuadrotorParams& params);

  // Full 4-rotor X-configuration allocation (used during pre-fault hover PID)
  AllocationResult allocateFourRotors(double f_cmd, const Vec3& M_cmd) const;

  // Tricopter allocation with Rotor 4 completely failed (T4 === 0, Eq. 4)
  AllocationResult allocateThreeRotors(double f_cmd, double M1_cmd, double M2_cmd) const;

  // Forward wrench map: rotor thrusts -> (total thrust f, body torques M)
  void thrustsToWrench(const Vec4& thrusts, bool rotor4_failed,
                       double& f_out, Vec3& M_out) const;

  // Compute rotor angular speeds omega_i = sqrt(T_i / b_L) [rad/s]
  Vec4 thrustsToRotorSpeeds(const Vec4& thrusts) const;

 private:
  QuadrotorParams params_;
  double d_; // X-config moment arm
};

} // namespace simha2025
