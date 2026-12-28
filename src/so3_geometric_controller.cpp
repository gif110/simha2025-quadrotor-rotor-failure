#include "simha2025/so3_geometric_controller.hpp"
#include "simha2025/so3_math.hpp"
#include <algorithm>
#include <cmath>

namespace simha2025 {

So3GeometricController::So3GeometricController(const So3ControlParams& params)
    : params_(params),
      sigma1_{params.a1, params.b1},
      sigma2_{params.a2, params.b2} {}

// ============================================================================
// [Step 1] Desired Attitude Construction on SO(3): R_d = [b_1d, b_2d, b_3d]
//
// Mathematical formulation (yaw-relinquished minimum-geodesic alignment):
//   Given current attitude R = [b_1, b_2, b_3] in SO(3) and desired thrust
//   direction b_3d = f_hat / ||f_hat||_2 in S^2:
//     v = b_3 x b_3d,   c = b_3^T b_3d = cos(theta)
//   For 1 + c > eps (theta < pi):
//     R_align = I + hat(v) + (1 / (1 + c)) * hat(v)^2   in SO(3)
//     R_d     = R_align * R                              in SO(3)
//   Antipodal fallback (1 + c <= eps, theta -> pi):
//     R_align = exp(pi * hat(b_1)),   R_d = R_align * R
//
// Key property under single-rotor failure (continuous yaw spin Omega_3 != 0):
//   1) R_d * e_3 = R_align * b_3 = b_3d  (exact thrust-axis tracking)
//   2) R_d^T R = exp(-theta * hat(n_body)) with n_body perp e_3, hence
//      e_R,3 === 0 identically regardless of unbounded yaw angle psi(t),
//      preventing the sign-flip instability of fixed-heading b_1c=[1,0,0]^T.
// ============================================================================
Mat3 So3GeometricController::constructDesiredAttitude(const Mat3& R, const Vec3& b3d) {
  const Vec3 b3 = R.col(2);
  const Vec3 b3d_unit = b3d.normalized();
  const Vec3 v = b3.cross(b3d_unit);            // v = b_3 x b_3d
  const double c = std::clamp(b3.dot(b3d_unit), -1.0, 1.0); // c = b_3^T b_3d

  Mat3 R_align;
  if (1.0 + c > 1e-8) {
    // Rodrigues/Cayley minimum-geodesic rotation: R_align = I + hat(v) + hat(v)^2 / (1 + c)
    const Mat3 V = hat(v);
    R_align = Mat3::Identity() + V + (V * V) * (1.0 / (1.0 + c));
  } else {
    // Antipodal fallback (theta ~= 180 deg): 180-deg flip about current body axis b_1
    const Vec3 axis = R.col(0).normalized();
    R_align = expSO3(M_PI * axis);
  }
  return projectSO3(R_align * R);               // R_d = R_align * R in SO(3)
}

// ============================================================================
// [Step 2] SO(3) Geometric Attitude Error:
//   Formula:  e_R = (1/2) * (R_d^T * R - R^T * R_d)^vee  in R^3
//   With yaw-aligned R_d, e_R(2) == 0 and [e_R(0), e_R(1)] captures pure
//   roll/pitch geometric error without yaw-angle cross-coupling.
// ============================================================================
Vec3 So3GeometricController::computeAttitudeError(const Mat3& R, const Mat3& R_d) {
  const Mat3 E = 0.5 * (R_d.transpose() * R - R.transpose() * R_d);
  return vee(E);
}

// ============================================================================
// Configuration Error Function on SO(3):
//   Formula:  Psi_SO3(R, R_d) = (1/2) * tr(I - R_d^T * R) in [0, 2]
//   Satisfies d/dt Psi_SO3(R, R_d) = e_R^T * e_Omega.
// ============================================================================
double So3GeometricController::computeAttitudePsi(const Mat3& R, const Mat3& R_d) {
  const Mat3 M = R_d.transpose() * R;
  const double trace_M = M(0, 0) + M(1, 1) + M(2, 2);
  return 0.5 * (3.0 - trace_M);
}

// ============================================================================
// [Step 3] Angular Velocity Error on so(3) ~= R^3:
//   Formula:  e_Omega = Omega - R^T * R_d * Omega_d  in R^3
// ============================================================================
Vec3 So3GeometricController::computeAngularVelocityError(const Mat3& R,
                                                         const Vec3& omega,
                                                         const Mat3& R_d,
                                                         const Vec3& omega_d) {
  return omega - R.transpose() * R_d * omega_d;
}

So3ControlOutput So3GeometricController::compute(const QuadrotorState& state,
                                                 const TrajectoryReference& ref) const {
  So3ControlOutput out;

  const double m0 = params_.nominal_mass;
  const double g = params_.g;
  const Vec3 e3 = Vec3::UnitZ();

  const Vec3 r1 = state.R.col(0);
  const Vec3 r2 = state.R.col(1);
  const Vec3 b3 = state.R.col(2); // Current thrust axis b_3 = R * e_3

  // ==========================================================================
  // Outer Loop: Bounded-Thrust SE(3) Position Law (Simha 2025, Eqs. 36-43)
  //   e_x = x - x_d,   e_v = v - v_d
  //   f_d = m_0 * a_d + m_0 * g * e_3
  //   f_hat = bar_sigma(e_x, e_v) + f_d
  //   b_3d = f_hat / ||f_hat||_2,   f = max(0, <f_hat, R e_3>)
  // ==========================================================================
  const Vec3 e_x = state.x - ref.x;
  const Vec3 e_v = state.v - ref.v;
  out.e_x = e_x;
  out.e_v = e_v;

  const Vec3 f_d = m0 * ref.a + m0 * g * e3; // Eq. (38)
  const Vec3 f_d_dot = m0 * ref.j;
  const Vec3 f_d_ddot = m0 * ref.s;

  Vec3 bar_sigma = Vec3::Zero();
  Vec3 z1 = Vec3::Zero();
  Vec3 z2 = Vec3::Zero();
  const double k1 = params_.k_1;
  const double k2 = params_.k_2;
  const double k1_over_k2 = k1 / k2;

  for (int i = 0; i < 3; ++i) {
    // Eq. (39): bar_sigma_i = -sigma_2((k1/k2)*e_v,i + sigma_1(k2*m0*e_v,i + k1*e_x,i))
    z1(i) = k2 * m0 * e_v(i) + k1 * e_x(i);
    z2(i) = k1_over_k2 * e_v(i) + sigma1_.eval(z1(i));
    bar_sigma(i) = -sigma2_.eval(z2(i));
  }

  const Vec3 f_hat = bar_sigma + f_d; // Eq. (37)
  const double f_hat_norm = std::max(f_hat.norm(), 1e-6);
  const Vec3 b3d = f_hat / f_hat_norm; // Desired thrust axis b_3d in S^2

  // Eq. (43): f = <f_hat, R e_3>, non-negative thrust command for rotor allocation
  const double f_proj = f_hat.dot(b3);
  out.f_proj = f_proj;
  out.f_cmd = std::max(0.0, f_proj);

  // ==========================================================================
  // Analytical Derivatives of b_3d (b_3d_dot, b_3d_ddot) for Feedforward Omega_d
  //   b_3_dot = R * (Omega x e_3) = -Omega_1 * r_2 + Omega_2 * r_1
  //   b_3d_dot  = (f_hat_dot - (b_3d^T f_hat_dot) b_3d) / ||f_hat||
  //   b_3d_ddot = (f_hat_ddot - 2 N_dot b_3d_dot - N_ddot b_3d) / ||f_hat||
  // ==========================================================================
  const Vec3 b3_dot = -state.omega(0) * r2 + state.omega(1) * r1;
  const Vec3 v_dot_nom = (out.f_cmd / m0) * b3 - g * e3;
  const Vec3 e_v_dot = v_dot_nom - ref.a;

  Vec3 bar_sigma_dot = Vec3::Zero();
  Vec3 z1_dot = Vec3::Zero();
  Vec3 z2_dot = Vec3::Zero();
  for (int i = 0; i < 3; ++i) {
    z1_dot(i) = k2 * m0 * e_v_dot(i) + k1 * e_v(i);
    const double s1_dot = sigma1_.deriv1(z1(i)) * z1_dot(i);
    z2_dot(i) = k1_over_k2 * e_v_dot(i) + s1_dot;
    bar_sigma_dot(i) = -sigma2_.deriv1(z2(i)) * z2_dot(i);
  }
  const Vec3 f_hat_dot = bar_sigma_dot + f_d_dot;

  const double N_dot = b3d.dot(f_hat_dot);
  const Vec3 b3d_dot = (f_hat_dot - N_dot * b3d) / f_hat_norm;

  const double f_dot_nom = (f_proj > 0.0) ? (f_hat_dot.dot(b3) + f_hat.dot(b3_dot)) : 0.0;
  const Vec3 v_ddot_nom = (f_dot_nom / m0) * b3 + (out.f_cmd / m0) * b3_dot;
  const Vec3 e_v_ddot = v_ddot_nom - ref.j;

  Vec3 bar_sigma_ddot = Vec3::Zero();
  for (int i = 0; i < 3; ++i) {
    const double z1_ddot = k2 * m0 * e_v_ddot(i) + k1 * e_v_dot(i);
    const double s1_ddot = sigma1_.deriv2(z1(i)) * z1_dot(i) * z1_dot(i) +
                           sigma1_.deriv1(z1(i)) * z1_ddot;
    const double z2_ddot = k1_over_k2 * e_v_ddot(i) + s1_ddot;
    bar_sigma_ddot(i) = -(sigma2_.deriv2(z2(i)) * z2_dot(i) * z2_dot(i) +
                          sigma2_.deriv1(z2(i)) * z2_ddot);
  }
  const Vec3 f_hat_ddot = bar_sigma_ddot + f_d_ddot;
  const double N_ddot = b3d_dot.dot(f_hat_dot) + b3d.dot(f_hat_ddot);
  const Vec3 b3d_ddot = (f_hat_ddot - 2.0 * N_dot * b3d_dot - N_ddot * b3d) / f_hat_norm;

  // ==========================================================================
  // Inner Loop: Yaw-Relinquished Geometric Attitude Controller on SO(3)
  // ==========================================================================

  // [1] Desired attitude matrix: R_d = R_align(b_3 -> b_3d) * R in SO(3)
  const Mat3 R_d = constructDesiredAttitude(state.R, b3d);
  out.R_d = R_d;

  // Desired angular velocity Omega_d and angular acceleration feedforward in R_d frame:
  //   omega_d^world     = b_3d x b_3d_dot    (minimal zero-yaw-spin inertial rate)
  //   omega_d_dot^world = b_3d x b_3d_ddot   (since b_3d_dot x b_3d_dot = 0)
  //   Omega_d           = R_d^T * (b_3d x b_3d_dot)  = [-b_2d^T b_3d_dot, b_1d^T b_3d_dot, 0]^T
  //   Omega_d_dot^ff    = R_d^T * (b_3d x b_3d_ddot)
  const Vec3 omega_d_world = b3d.cross(b3d_dot);
  const Vec3 omega_d_dot_world = b3d.cross(b3d_ddot);
  const Vec3 omega_d = R_d.transpose() * omega_d_world;
  const Vec3 omega_d_dot_ff = R_d.transpose() * omega_d_dot_world;
  out.omega_d = omega_d;

  // [2] SO(3) attitude error:
  //   e_R     = (1/2) * (R_d^T * R - R^T * R_d)^vee
  //   Psi_SO3 = (1/2) * tr(I - R_d^T * R)
  const Vec3 e_R = computeAttitudeError(state.R, R_d);
  out.e_R = e_R;
  out.psi_so3 = computeAttitudePsi(state.R, R_d);

  // [3] Angular velocity error:
  //   e_Omega = Omega - R^T * R_d * Omega_d
  const Vec3 e_Omega = computeAngularVelocityError(state.R, state.omega, R_d, omega_d);
  out.e_Omega = e_Omega;

  // [4] Geometric attitude control law on SO(3) (Lee et al., 2010), yaw relinquished:
  //   M_full = -k_R * e_R
  //            - k_Omega * e_Omega
  //            + Omega x (J_0 * Omega)
  //            - J_0 * (hat(Omega) * R^T * R_d * Omega_d - R^T * R_d * Omega_d_dot^ff)
  //
  // Note on high-speed yaw spin (Omega_3 ~ 300 deg/s):
  //   - Omega x (J_0 * Omega) cancels rigid-body gyroscopic coupling (J_0*Omega) x Omega
  //     in Eq. (1d) J*Omega_dot = (J*Omega) x Omega + g_r - tau_d + M.
  //   - -J_0 * hat(Omega) * (R^T R_d Omega_d) accounts for the spinning body-frame
  //     precession of the desired inertial rate vector omega_d^world.
  //   - Yaw moment M_3 is relinquished (set to 0) because only 3 rotors operate.
  const Mat3 J0 = params_.J0_diag.asDiagonal();
  const Vec3 RT_Rd_Omega_d = state.R.transpose() * R_d * omega_d;
  const Vec3 RT_Rd_Omega_d_dot = state.R.transpose() * R_d * omega_d_dot_ff;

  const Vec3 coriolis = state.omega.cross(J0 * state.omega);
  const Vec3 ff_accel = J0 * (hat(state.omega) * RT_Rd_Omega_d - RT_Rd_Omega_d_dot);

  const Vec3 M_full = -params_.k_R * e_R
                      - params_.k_Omega * e_Omega
                      + coriolis
                      - ff_accel;

  // Relinquish yaw torque M_3 = 0 and saturate roll/pitch torques [M_1, M_2]
  const double M1 = std::clamp(M_full(0), -params_.max_torque, params_.max_torque);
  const double M2 = std::clamp(M_full(1), -params_.max_torque, params_.max_torque);
  out.M_cmd = Vec3(M1, M2, 0.0);

  return out;
}

} // namespace simha2025
