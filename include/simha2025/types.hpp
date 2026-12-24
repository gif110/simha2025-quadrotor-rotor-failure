#pragma once

#include <Eigen/Dense>
#include <array>

namespace simha2025 {

using Vec2 = Eigen::Vector2d;
using Vec3 = Eigen::Vector3d;
using Vec4 = Eigen::Vector4d;
using Mat3 = Eigen::Matrix3d;

struct QuadrotorParams {
  // Physical parameters from Simha & Ambroziak (Scientific Reports, 2025)
  double mass = 1.0;        // Nominal mass m [kg]
  double g = 9.81;          // Gravity [m/s^2]
  double arm_length = 0.53;    // Arm length l [m] (X-config moment arm d = l/sqrt(2) ~= 0.375 m)
  double lift_coeff = 3.2e-6;  // b_L = C_l [N / (rad/s)^2]
  double drag_coeff = 0.008;   // C_d [Nm / N] relating D_i = C_d * T_i (steady Omega_3 ~ 300 deg/s)
  double rotor_inertia = 5.0e-5; // J_r [kg m^2]
  double max_rotor_thrust = 20.0; // Per-rotor saturation [N]
  double max_torque = 15.0;       // Commanded roll/pitch torque saturation [Nm]

  // Actual coupled inertia matrix J (used in plant simulation)
  Mat3 J = (Mat3() << 0.0972, 0.0194, 0.0195,
                      0.0194, 0.0974, 0.0317,
                      0.0195, 0.0317, 0.1584).finished();

  // Nominal diagonal inertia matrix J_0 (used in control design)
  Vec3 J0_diag = Vec3(0.081, 0.0812, 0.1320);

  // Aerodynamic rotational drag matrix K_d = diag(0.7, 0.7, 1.4) * 1e-4
  Vec3 Kd_diag = Vec3(0.7e-4, 0.7e-4, 1.4e-4);

  // Moment arm projected onto X-configuration roll/pitch axes: d = l / sqrt(2)
  double moment_arm() const { return arm_length / std::sqrt(2.0); }
};

struct GeometricControlParams {
  // Controller gains from Simha & Ambroziak (2025), Numerical Simulations
  double k_q = 8.0;
  double k_omega = 10.0;
  double k_x = 2.0;    // k_1 = k_x
  double k_v = 3.0;    // k_v = k_1 / k_2 + k_2 * m_0  (for m_0=1, k_1=2 => k_2=1)
  double k_1 = 2.0;
  double k_2 = 1.0;
  double alpha = 80.0; // Reduced attitude potential weight in Eq. (25) (satisfies Eq. 26 at 140 deg)
  double delta = 3.0e-3; // Uncertainty bound Delta
  double tol = 1.0e-3;   // Boundary layer tolerance for U_Delta (Eq. 24)

  // Smooth linear saturation parameters (Definition 3.2.1 & Eq. 36):
  //   0 < a1 <= b1, 0 < a2 <= b2, b1 < a2 / 2, b2 < inf ||f_d||_inf (~9.81 N)
  double a1 = 2.5;
  double b1 = 3.2;
  double a2 = 7.0;
  double b2 = 8.5;

  // Nominal mass & inertia used inside controller (decoupled from perturbed plant)
  double nominal_mass = 1.0;
  double g = 9.81;
  Vec3 J0_diag = Vec3(0.081, 0.0812, 0.1320);
  double max_torque = 15.0;
};

struct QuadrotorState {
  Vec3 x = Vec3::Zero();       // Inertial position [m]
  Vec3 v = Vec3::Zero();       // Inertial velocity [m/s]
  Mat3 R = Mat3::Identity();   // Rotation matrix body -> inertial in SO(3)
  Vec3 omega = Vec3::Zero();   // Body angular velocity [rad/s]
  Vec4 rotor_thrusts = Vec4::Zero(); // Actual rotor thrusts (used when motor lag enabled)
};

struct TrajectoryReference {
  Vec3 x = Vec3::Zero();
  Vec3 v = Vec3::Zero();
  Vec3 a = Vec3::Zero();
  Vec3 j = Vec3::Zero(); // jerk
  Vec3 s = Vec3::Zero(); // snap
  double yaw = 0.0;
  double yaw_rate = 0.0;
};

struct GeometricControlOutput {
  double f_proj = 0.0;         // Signed thrust projection <f_hat, R e_3> (Eq. 43) [N]
  double f_cmd = 0.0;          // Non-negative total thrust command max(0, f_proj) [N]
  Vec2 U = Vec2::Zero();       // Reduced attitude acceleration input [rad/s^2]
  Vec3 M_cmd = Vec3::Zero();   // Commanded body torques [M1, M2, 0] [Nm]
  Vec3 q = Vec3::UnitZ();      // Current thrust direction R e3
  Vec3 q_d = Vec3::UnitZ();    // Desired thrust direction
  Vec3 e_x = Vec3::Zero();     // Position error x - x_d
  Vec3 e_v = Vec3::Zero();     // Velocity error v - v_d
  Vec3 e_q = Vec3::Zero();     // Reduced attitude error vector d_1 Psi
  Vec2 e_omega = Vec2::Zero(); // Reduced angular rate error
  double psi = 0.0;            // Reduced attitude error function Psi(q, q_d) in [0, 2]
};

struct RealismConfig {
  // All optional realism extensions are OFF by default to strictly match the paper.
  double motor_tau = 0.0;      // First-order motor lag time constant [s] (0 = instant)
  double fault_delay = 0.0;    // Fault detection/switching delay [s] (0 = instant)
  double noise_pos = 0.0;      // Additive Gaussian position noise std [m]
  double noise_vel = 0.0;      // Additive Gaussian velocity noise std [m/s]
  double noise_omega = 0.0;    // Additive Gaussian gyro noise std [rad/s]
  unsigned int noise_seed = 42;
};

} // namespace simha2025
