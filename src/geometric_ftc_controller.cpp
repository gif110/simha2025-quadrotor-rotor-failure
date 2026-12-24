#include "simha2025/geometric_ftc_controller.hpp"
#include <algorithm>
#include <cmath>

namespace simha2025 {

double SmoothSaturation::eval(double s) const {
  const double abs_s = std::abs(s);
  if (abs_s <= a) {
    return s;
  }
  const double L = std::max(b - a, 1e-9);
  const double sign = (s >= 0.0) ? 1.0 : -1.0;
  return sign * (a + L * std::tanh((abs_s - a) / L));
}

double SmoothSaturation::deriv1(double s) const {
  const double abs_s = std::abs(s);
  if (abs_s <= a) {
    return 1.0;
  }
  const double L = std::max(b - a, 1e-9);
  const double th = std::tanh((abs_s - a) / L);
  return 1.0 - th * th; // sech^2
}

double SmoothSaturation::deriv2(double s) const {
  const double abs_s = std::abs(s);
  if (abs_s <= a) {
    return 0.0;
  }
  const double L = std::max(b - a, 1e-9);
  const double sign = (s >= 0.0) ? 1.0 : -1.0;
  const double th = std::tanh((abs_s - a) / L);
  const double sech2 = 1.0 - th * th;
  return -sign * (2.0 / L) * sech2 * th;
}

GeometricFtcController::GeometricFtcController(const GeometricControlParams& params)
    : params_(params),
      sigma1_{params.a1, params.b1},
      sigma2_{params.a2, params.b2} {}

double GeometricFtcController::reducedAttitudePsi(const Vec3& q, const Vec3& q_d) {
  const double s = std::clamp(q_d.dot(q), -1.0, 1.0);
  // Eq. (10): Psi(q, q_d) = 2 - sqrt(2) * sqrt(1 + q_d^T q)
  return 2.0 - std::sqrt(2.0 * std::max(0.0, 1.0 + s));
}

Vec3 GeometricFtcController::reducedAttitudeError(const Vec3& q, const Vec3& q_d) {
  const double s = std::clamp(q_d.dot(q), -1.0 + 1e-8, 1.0);
  const double denom = std::sqrt(2.0 * (1.0 + s));
  // Eq. (12)-(13): e_q = d_1 Psi = (1 / sqrt(2*(1 + q_d^T q))) * (q x (q x q_d))
  return q.cross(q.cross(q_d)) / denom;
}

Vec3 GeometricFtcController::transportMap(const Vec3& q, const Vec3& q_d, const Vec3& q_d_dot) {
  // Eq. (15): T_{S^2}(q, q_d) . v = (q_d x v) x q
  return (q_d.cross(q_d_dot)).cross(q);
}

GeometricControlOutput GeometricFtcController::compute(const QuadrotorState& state,
                                                       const TrajectoryReference& ref) const {
  GeometricControlOutput out;

  const double m0 = params_.nominal_mass;
  const double g = params_.g;
  const Vec3 e3 = Vec3::UnitZ();

  // Body axes in inertial frame
  const Vec3 r1 = state.R.col(0);
  const Vec3 r2 = state.R.col(1);
  const Vec3 q = state.R.col(2); // Eq. (7): q = R e_3
  out.q = q;

  // =========================================================================
  // Stage 2 (Outer Loop): Position Tracking Controller on SE(3) (Eqs. 36-43)
  // =========================================================================
  const Vec3 e_x = state.x - ref.x;
  const Vec3 e_v = state.v - ref.v;
  out.e_x = e_x;
  out.e_v = e_v;

  const Vec3 f_d = m0 * ref.a + m0 * g * e3; // Eq. (38)
  const Vec3 f_d_dot = m0 * ref.j;
  const Vec3 f_d_ddot = m0 * ref.s;

  // Nested smooth saturation bar_sigma(e_x, e_v) (Eq. 39)
  Vec3 bar_sigma = Vec3::Zero();
  Vec3 z1 = Vec3::Zero();
  Vec3 z2 = Vec3::Zero();
  const double k1 = params_.k_1;
  const double k2 = params_.k_2;
  const double k1_over_k2 = k1 / k2;

  for (int i = 0; i < 3; ++i) {
    z1(i) = k2 * m0 * e_v(i) + k1 * e_x(i);
    z2(i) = k1_over_k2 * e_v(i) + sigma1_.eval(z1(i));
    bar_sigma(i) = -sigma2_.eval(z2(i));
  }

  const Vec3 f_hat = bar_sigma + f_d; // Eq. (37)
  const double f_hat_norm = std::max(f_hat.norm(), 1e-6);
  const Vec3 q_d = f_hat / f_hat_norm; // Eq. (42)
  out.q_d = q_d;

  // Eq. (43): f = <f_hat, R e_3>
  const double f_proj = f_hat.dot(q);
  out.f_proj = f_proj;
  out.f_cmd = std::max(0.0, f_proj);

  // =========================================================================
  // Analytic derivatives of q_d: q_d_dot and q_d_ddot
  // =========================================================================
  // Nominal closed-loop translational acceleration under current thrust vector
  // Right-handed SO(3) kinematics: R_dot = R * hat(Omega) => q_dot = R*(Omega x e3) = -Omega_1*r2 + Omega_2*r1
  const Vec3 q_dot = -state.omega(0) * r2 + state.omega(1) * r1;
  const Vec3 v_dot_nom = (out.f_cmd / m0) * q - g * e3;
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

  const double N_dot = q_d.dot(f_hat_dot);
  const Vec3 q_d_dot = (f_hat_dot - N_dot * q_d) / f_hat_norm;

  // Second derivative (jerk -> snap) for exact Omega_d_dot
  const double f_dot_nom = (f_proj > 0.0) ? (f_hat_dot.dot(q) + f_hat.dot(q_dot)) : 0.0;
  const Vec3 v_ddot_nom = (f_dot_nom / m0) * q + (out.f_cmd / m0) * q_dot;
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
  const double N_ddot = q_d_dot.dot(f_hat_dot) + q_d.dot(f_hat_ddot);
  const Vec3 q_d_ddot = (f_hat_ddot - 2.0 * N_dot * q_d_dot - N_ddot * q_d) / f_hat_norm;

  // =========================================================================
  // Stage 1 (Inner Loop): Reduced Attitude Tracking on SO(3) (Eqs. 10-25)
  // =========================================================================
  const double s = std::clamp(q_d.dot(q), -1.0 + 1e-8, 1.0);
  const double eta = std::sqrt(2.0 * (1.0 + s));
  out.psi = 2.0 - eta; // Eq. (10)

  const Vec3 e_q = (s * q - q_d) / eta; // Eq. (12)-(13): q x (q x q_d) / eta
  out.e_q = e_q;

  // Eq. (15) & Eq. (22)-(23): desired horizontal angular velocity Omega_d
  // Matching right-handed q_dot = -Omega_1 * r2 + Omega_2 * r1 = w_d:
  //   Omega_{d,1} = <-r2, w_d>,  Omega_{d,2} = <r1, w_d>
  const Vec3 T_qd_dot = transportMap(q, q_d, q_d_dot);
  const Vec3 w_d = T_qd_dot - params_.k_q * e_q;
  const Vec2 omega_d(-r2.dot(w_d), r1.dot(w_d));

  // Analytic derivative of e_q and w_d -> Omega_d_dot
  const double s_dot = q_d_dot.dot(q) + q_d.dot(q_dot);
  const double eta_dot = s_dot / eta;
  const Vec3 e_q_dot = -(eta_dot / eta) * e_q + (s_dot * q + s * q_dot - q_d_dot) / eta;
  const Vec3 T_qd_dot_dt = (q_d.cross(q_d_ddot)).cross(q) + (q_d.cross(q_d_dot)).cross(q_dot);
  const Vec3 w_d_dot = T_qd_dot_dt - params_.k_q * e_q_dot;

  // Because r1_dot = omega_3 * r2 - omega_2 * q and r2_dot = -omega_3 * r1 + omega_1 * q,
  // and w_d is orthogonal to q:
  //   d/dt <-r2, w_d> =  omega_3 * <r1, w_d>  - <r2, w_d_dot> =  omega_3 * omega_d(1) - <r2, w_d_dot>
  //   d/dt < r1, w_d> =  omega_3 * <r2, w_d>  + <r1, w_d_dot> = -omega_3 * omega_d(0) + <r1, w_d_dot>
  const double omega3 = state.omega(2);
  const Vec2 omega_d_dot(omega3 * omega_d(1) - r2.dot(w_d_dot),
                         -omega3 * omega_d(0) + r1.dot(w_d_dot));

  const Vec2 omega_tilde(state.omega(0), state.omega(1));
  const Vec2 e_omega = omega_tilde - omega_d;
  out.e_omega = e_omega;

  // Coriolis coupling term f_J(Omega) using nominal diagonal J_0
  const double J1 = params_.J0_diag(0);
  const double J2 = params_.J0_diag(1);
  const double J3 = params_.J0_diag(2);
  const Vec2 f_J(((J2 - J3) / J1) * state.omega(1) * omega3,
                 ((J3 - J1) / J2) * state.omega(0) * omega3);

  // Robust boundary-layer compensation U_Delta (Eq. 24)
  const double e_omega_norm = e_omega.norm();
  Vec2 U_delta = Vec2::Zero();
  if (e_omega_norm > params_.tol) {
    U_delta = e_omega / e_omega_norm;
  } else {
    U_delta = e_omega / std::max(params_.tol, 1e-9);
  }
  const double omega_t_norm = omega_tilde.norm();
  const double robust_mag = (omega_t_norm + omega_t_norm * omega_t_norm) * params_.delta;

  // Eq. (25): Reduced attitude control input U = [U1, U2]^T
  // Ensures V1_dot = alpha * <e_q, q_dot - T*q_d_dot> + e_omega^T e_omega_dot cancels cross term:
  //   <e_q, -e_omega_1 * r2 + e_omega_2 * r1> = e_omega^T [<-r2, e_q>, <r1, e_q>]^T
  const Vec2 att_grad(-e_q.dot(r2), e_q.dot(r1));
  Vec2 U = -params_.alpha * att_grad
           - params_.k_omega * e_omega
           - f_J
           + omega_d_dot
           - U_delta * robust_mag;

  out.U = U;
  // Convert reduced angular accelerations U = [M1/J1, M2/J2]^T to body torques
  const double M1 = std::clamp(J1 * U(0), -params_.max_torque, params_.max_torque);
  const double M2 = std::clamp(J2 * U(1), -params_.max_torque, params_.max_torque);
  out.M_cmd = Vec3(M1, M2, 0.0);

  return out;
}

} // namespace simha2025
