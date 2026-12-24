#include "simha2025/quadrotor_plant.hpp"
#include "simha2025/so3_math.hpp"
#include <algorithm>
#include <cmath>

namespace simha2025 {

QuadrotorPlant::QuadrotorPlant(const QuadrotorParams& params, const RealismConfig& realism)
    : params_(params),
      realism_(realism),
      allocator_(params),
      J_inv_(params.J.inverse()) {}

QuadrotorPlant::Derivative QuadrotorPlant::computeDerivative(const QuadrotorState& s,
                                                             double f_total,
                                                             const Vec3& M_total,
                                                             const Vec4& thrusts,
                                                             bool rotor4_failed,
                                                             const Vec3& ext_force) const {
  Derivative d;
  d.dx = s.v;

  // Eq. (1b): m * v_dot = -m*g*e3 + f * R * e3 + d_ext(t)
  const Vec3 thrust_world = f_total * s.R.col(2);
  d.dv = Vec3(0.0, 0.0, -params_.g) + (thrust_world + ext_force) / params_.mass;

  // Eq. (1c): R_dot = R * hat(Omega)
  d.omega = s.omega;

  // Eq. (2): Gyroscopic torque g_r = J_r * (Omega x e3) * (w1 - w2 + w3 [- w4])
  const Vec4 w_rot = allocator_.thrustsToRotorSpeeds(thrusts);
  const double w_net = w_rot(0) - w_rot(1) + w_rot(2) - (rotor4_failed ? 0.0 : w_rot(3));
  const Vec3 g_r = params_.rotor_inertia * s.omega.cross(Vec3::UnitZ()) * w_net;

  // Eq. (3): Aerodynamic rotational drag tau_d = ||Omega|| * K_d * Omega
  const Vec3 tau_d = s.omega.norm() * params_.Kd_diag.cwiseProduct(s.omega);

  // Eq. (1d): J * Omega_dot = (J * Omega) x Omega + g_r - tau_d + M
  const Vec3 rhs = (params_.J * s.omega).cross(s.omega) + g_r - tau_d + M_total;
  d.domega = J_inv_ * rhs;

  return d;
}

void QuadrotorPlant::step(QuadrotorState& state,
                          const Vec4& rotor_thrusts_cmd,
                          bool rotor4_failed,
                          const Vec3& ext_force,
                          double dt) const {
  // Enforce rotor 4 complete failure and non-negativity/saturation
  Vec4 cmd = rotor_thrusts_cmd;
  for (int i = 0; i < 4; ++i) {
    cmd(i) = std::clamp(cmd(i), 0.0, params_.max_rotor_thrust);
  }
  if (rotor4_failed) {
    cmd(3) = 0.0;
  }

  // Optional first-order motor lag (OFF by default when motor_tau <= 0)
  if (realism_.motor_tau > 1e-9) {
    const double alpha = 1.0 - std::exp(-dt / realism_.motor_tau);
    state.rotor_thrusts += alpha * (cmd - state.rotor_thrusts);
    if (rotor4_failed) {
      state.rotor_thrusts(3) = 0.0;
    }
  } else {
    state.rotor_thrusts = cmd;
  }

  double f_total = 0.0;
  Vec3 M_total = Vec3::Zero();
  allocator_.thrustsToWrench(state.rotor_thrusts, rotor4_failed, f_total, M_total);

  // 4th-order Lie-group geometric RK4 (Munthe-Kaas style on SO(3) x R^3):
  // Guarantees R stays strictly on SO(3) even under high-rate yaw spinning.
  auto advance = [&](const QuadrotorState& base, const Derivative& k, double h) {
    QuadrotorState next = base;
    next.x = base.x + h * k.dx;
    next.v = base.v + h * k.dv;
    next.R = base.R * expSO3(h * k.omega);
    next.omega = base.omega + h * k.domega;
    return next;
  };

  const Derivative k1 = computeDerivative(state, f_total, M_total, state.rotor_thrusts,
                                          rotor4_failed, ext_force);
  const Derivative k2 = computeDerivative(advance(state, k1, 0.5 * dt), f_total, M_total,
                                          state.rotor_thrusts, rotor4_failed, ext_force);
  const Derivative k3 = computeDerivative(advance(state, k2, 0.5 * dt), f_total, M_total,
                                          state.rotor_thrusts, rotor4_failed, ext_force);
  const Derivative k4 = computeDerivative(advance(state, k3, dt), f_total, M_total,
                                          state.rotor_thrusts, rotor4_failed, ext_force);

  state.x += (dt / 6.0) * (k1.dx + 2.0 * k2.dx + 2.0 * k3.dx + k4.dx);
  state.v += (dt / 6.0) * (k1.dv + 2.0 * k2.dv + 2.0 * k3.dv + k4.dv);
  const Vec3 phi_step = (dt / 6.0) * (k1.omega + 2.0 * k2.omega + 2.0 * k3.omega + k4.omega);
  state.R = projectSO3(state.R * expSO3(phi_step));
  state.omega += (dt / 6.0) * (k1.domega + 2.0 * k2.domega + 2.0 * k3.domega + k4.domega);
}

void QuadrotorPlant::stepDirectWrench(QuadrotorState& state,
                                      double f_wrench,
                                      double M1_wrench,
                                      double M2_wrench,
                                      const Vec4& allocated_thrusts,
                                      const Vec3& ext_force,
                                      double dt) const {
  Vec4 thrusts = allocated_thrusts;
  for (int i = 0; i < 3; ++i) {
    thrusts(i) = std::clamp(thrusts(i), 0.0, params_.max_rotor_thrust);
  }
  thrusts(3) = 0.0;

  if (realism_.motor_tau > 1e-9) {
    const double alpha = 1.0 - std::exp(-dt / realism_.motor_tau);
    state.rotor_thrusts += alpha * (thrusts - state.rotor_thrusts);
    state.rotor_thrusts(3) = 0.0;
  } else {
    state.rotor_thrusts = thrusts;
  }

  double f_alloc = 0.0;
  Vec3 M_alloc = Vec3::Zero();
  allocator_.thrustsToWrench(state.rotor_thrusts, true, f_alloc, M_alloc);

  const double M1 = std::clamp(M1_wrench, -params_.max_torque, params_.max_torque);
  const double M2 = std::clamp(M2_wrench, -params_.max_torque, params_.max_torque);
  const Vec3 M_total(M1, M2, M_alloc(2));

  auto advance = [&](const QuadrotorState& base, const Derivative& k, double h) {
    QuadrotorState next = base;
    next.x = base.x + h * k.dx;
    next.v = base.v + h * k.dv;
    next.R = base.R * expSO3(h * k.omega);
    next.omega = base.omega + h * k.domega;
    return next;
  };

  const Derivative k1 = computeDerivative(state, f_wrench, M_total, state.rotor_thrusts,
                                          true, ext_force);
  const Derivative k2 = computeDerivative(advance(state, k1, 0.5 * dt), f_wrench, M_total,
                                          state.rotor_thrusts, true, ext_force);
  const Derivative k3 = computeDerivative(advance(state, k2, 0.5 * dt), f_wrench, M_total,
                                          state.rotor_thrusts, true, ext_force);
  const Derivative k4 = computeDerivative(advance(state, k3, dt), f_wrench, M_total,
                                          state.rotor_thrusts, true, ext_force);

  state.x += (dt / 6.0) * (k1.dx + 2.0 * k2.dx + 2.0 * k3.dx + k4.dx);
  state.v += (dt / 6.0) * (k1.dv + 2.0 * k2.dv + 2.0 * k3.dv + k4.dv);
  const Vec3 phi_step = (dt / 6.0) * (k1.omega + 2.0 * k2.omega + 2.0 * k3.omega + k4.omega);
  state.R = projectSO3(state.R * expSO3(phi_step));
  state.omega += (dt / 6.0) * (k1.domega + 2.0 * k2.domega + 2.0 * k3.domega + k4.domega);
}

} // namespace simha2025
