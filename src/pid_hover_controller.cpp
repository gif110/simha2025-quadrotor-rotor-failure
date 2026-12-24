#include "simha2025/pid_hover_controller.hpp"
#include "simha2025/so3_math.hpp"
#include <algorithm>
#include <cmath>

namespace simha2025 {

PidHoverController::PidHoverController(const PidHoverParams& params) : params_(params) {}

void PidHoverController::reset() { int_z_ = 0.0; }

void PidHoverController::compute(const QuadrotorState& state,
                                 const TrajectoryReference& ref,
                                 double dt,
                                 double& f_cmd,
                                 Vec3& M_cmd) {
  const Vec3 e_x = ref.x - state.x;
  const Vec3 e_v = ref.v - state.v;

  int_z_ = std::clamp(int_z_ + e_x(2) * dt, -2.0, 2.0);

  // Outer-loop position PID -> desired inertial acceleration
  const double ax_des = ref.a(0) + params_.kp_xy * e_x(0) + params_.kd_xy * e_v(0);
  const double ay_des = ref.a(1) + params_.kp_xy * e_x(1) + params_.kd_xy * e_v(1);
  const double az_des = ref.a(2) + params_.kp_z * e_x(2) + params_.ki_z * int_z_ +
                        params_.kd_z * e_v(2);

  const Vec3 rpy = rotationToRPY(state.R);
  const double roll = rpy(0);
  const double pitch = rpy(1);
  const double yaw = rpy(2);

  const double c_phi = std::max(std::cos(roll) * std::cos(pitch), 0.25);
  f_cmd = std::max(0.0, params_.nominal_mass * (params_.g + az_des) / c_phi);

  // Small-angle horizontal mapping to desired roll & pitch
  const double cy = std::cos(yaw);
  const double sy = std::sin(yaw);
  const double pitch_des = std::clamp((ax_des * cy + ay_des * sy) / params_.g,
                                      -params_.max_tilt_rad, params_.max_tilt_rad);
  const double roll_des = std::clamp((ax_des * sy - ay_des * cy) / params_.g,
                                     -params_.max_tilt_rad, params_.max_tilt_rad);

  // Wrapped yaw error
  double e_yaw = ref.yaw - yaw;
  while (e_yaw > M_PI) e_yaw -= 2.0 * M_PI;
  while (e_yaw < -M_PI) e_yaw += 2.0 * M_PI;

  // Inner-loop attitude PD
  const double u_roll = params_.kp_att * (roll_des - roll) - params_.kd_att * state.omega(0);
  const double u_pitch = params_.kp_att * (pitch_des - pitch) - params_.kd_att * state.omega(1);
  const double u_yaw = params_.kp_yaw * e_yaw + params_.kd_yaw * (ref.yaw_rate - state.omega(2));

  M_cmd = Vec3(params_.J0_diag(0) * u_roll,
               params_.J0_diag(1) * u_pitch,
               params_.J0_diag(2) * u_yaw);
}

} // namespace simha2025
