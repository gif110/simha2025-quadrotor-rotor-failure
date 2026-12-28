#pragma once

#include "simha2025/geometric_ftc_controller.hpp"
#include "simha2025/types.hpp"

namespace simha2025 {

// Parameters for the yaw-relinquished SO(3) geometric attitude controller
// paired with the bounded-thrust SE(3) outer loop and verified 3-rotor allocator.
struct So3ControlParams {
  // Attitude and angular-rate gains on SO(3) [Nm] and [Nm*s]
  // Chosen to match the closed-loop bandwidth of Simha (2025) (J_0 * alpha ~ 6.5 Nm,
  // J_0 * k_omega ~ 0.81 Nm*s) while keeping roll/pitch critically damped.
  double k_R = 6.5;       // Attitude error gain k_R for e_R = 0.5*(R_d^T R - R^T R_d)^vee
  double k_Omega = 1.0;   // Angular velocity error gain k_Omega for e_Omega = Omega - R^T R_d Omega_d

  // Outer-loop SE(3) nested smooth-saturation position controller gains (Simha 2025, Eqs. 36-39)
  double k_1 = 2.0;
  double k_2 = 1.0;
  double a1 = 2.5;
  double b1 = 3.2;
  double a2 = 7.0;
  double b2 = 8.5;

  // Nominal inertial parameters used inside the controller (decoupled from actual plant J)
  double nominal_mass = 1.0;
  double g = 9.81;
  Vec3 J0_diag = Vec3(0.081, 0.0812, 0.1320);
  double max_torque = 15.0; // Commanded roll/pitch torque saturation [Nm]
};

// Full diagnostic output of the SO(3) geometric attitude controller.
struct So3ControlOutput {
  double f_proj = 0.0;          // Signed thrust projection <f_hat, R e_3> [N]
  double f_cmd = 0.0;           // Non-negative total thrust command max(0, f_proj) [N]
  Mat3 R_d = Mat3::Identity();  // Constructed desired rotation matrix R_d in SO(3)
  Vec3 omega_d = Vec3::Zero();  // Desired angular velocity Omega_d in R_d frame [rad/s]
  Vec3 e_x = Vec3::Zero();      // Position error x - x_d [m]
  Vec3 e_v = Vec3::Zero();      // Velocity error v - v_d [m/s]
  Vec3 e_R = Vec3::Zero();      // SO(3) attitude error 0.5*(R_d^T R - R^T R_d)^vee [rad]
  Vec3 e_Omega = Vec3::Zero();  // Angular velocity error Omega - R^T R_d Omega_d [rad/s]
  Vec3 M_cmd = Vec3::Zero();    // Reduced body torque command [M1, M2, 0]^T [Nm]
  double psi_so3 = 0.0;         // SO(3) configuration error 0.5*tr(I - R_d^T R) in [0, 2]
};

// Yaw-relinquished geometric attitude tracking controller on SO(3) for 3-rotor FTC.
// Complements GeometricFtcController (Simha 2025 S^2 reduced-attitude vector formulation)
// with an explicit R_d in SO(3), e_R, e_Omega, and Lee-style geometric moment law
// whose roll/pitch torques [M1, M2] feed directly into the verified 3-rotor allocator.
class So3GeometricController {
 public:
  explicit So3GeometricController(const So3ControlParams& params);

  // Compute total thrust f_cmd and reduced torques M_cmd = [M1, M2, 0]^T
  So3ControlOutput compute(const QuadrotorState& state,
                           const TrajectoryReference& ref) const;

  // Exposed static geometric primitives for unit testing and mathematical verification:
  // 1) Yaw-aligned minimum-geodesic desired attitude R_d in SO(3) mapping b3 -> b3d
  static Mat3 constructDesiredAttitude(const Mat3& R, const Vec3& b3d);

  // 2) Standard SO(3) attitude error e_R = 0.5 * (R_d^T R - R^T R_d)^vee
  static Vec3 computeAttitudeError(const Mat3& R, const Mat3& R_d);

  // 3) Standard SO(3) configuration error Psi_SO3 = 0.5 * tr(I - R_d^T R)
  static double computeAttitudePsi(const Mat3& R, const Mat3& R_d);

  // 4) Angular velocity error e_Omega = Omega - R^T R_d Omega_d
  static Vec3 computeAngularVelocityError(const Mat3& R,
                                          const Vec3& omega,
                                          const Mat3& R_d,
                                          const Vec3& omega_d);

  const So3ControlParams& params() const { return params_; }

 private:
  So3ControlParams params_;
  SmoothSaturation sigma1_;
  SmoothSaturation sigma2_;
};

} // namespace simha2025
