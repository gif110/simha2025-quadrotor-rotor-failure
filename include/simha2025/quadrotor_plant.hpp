#pragma once

#include "simha2025/control_allocator.hpp"
#include "simha2025/types.hpp"

namespace simha2025 {

// Rigid-body quadrotor plant on SE(3) (Eqs. 1-6) with Lie-group geometric RK4 integration.
class QuadrotorPlant {
 public:
  QuadrotorPlant(const QuadrotorParams& params,
                 const RealismConfig& realism = RealismConfig{});

  // Advance state by dt using 4th-order Lie-group RK4 on SO(3) x R^3.
  // rotor_thrusts_cmd: commanded [T1, T2, T3, T4] [N].
  // rotor4_failed: if true, enforces T4 = 0 in dynamics and gyroscopic term.
  // ext_force: additive translational disturbance force in inertial frame [N].
  void step(QuadrotorState& state,
            const Vec4& rotor_thrusts_cmd,
            bool rotor4_failed,
            const Vec3& ext_force,
            double dt) const;

  // Idealized Track (i) SE(3) step (Eqs. 1-4, 25, 43) applying (f, M1, M2) directly
  // with yaw drag torque M3 and gyroscopic torque g_r derived from allocated thrusts.
  void stepDirectWrench(QuadrotorState& state,
                        double f_wrench,
                        double M1_wrench,
                        double M2_wrench,
                        const Vec4& allocated_thrusts,
                        const Vec3& ext_force,
                        double dt) const;

  const QuadrotorParams& params() const { return params_; }
  const ControlAllocator& allocator() const { return allocator_; }

 private:
  struct Derivative {
    Vec3 dx;
    Vec3 dv;
    Vec3 omega;   // body rate generating Rdot = R * hat(omega)
    Vec3 domega;
  };

  Derivative computeDerivative(const QuadrotorState& s,
                               double f_total,
                               const Vec3& M_total,
                               const Vec4& thrusts,
                               bool rotor4_failed,
                               const Vec3& ext_force) const;

  QuadrotorParams params_;
  RealismConfig realism_;
  ControlAllocator allocator_;
  Mat3 J_inv_;
};

} // namespace simha2025
