#include "simha2025/control_allocator.hpp"
#include "simha2025/pid_hover_controller.hpp"
#include "simha2025/quadrotor_plant.hpp"
#include "simha2025/so3_geometric_controller.hpp"
#include "simha2025/so3_math.hpp"
#include "simha2025/trajectory.hpp"

#include <cmath>
#include <iostream>
#include <string>

using namespace simha2025;

namespace {

int g_failures = 0;

void check(bool cond, const std::string& msg) {
  if (!cond) {
    std::cerr << "[FAIL] " << msg << "\n";
    ++g_failures;
  } else {
    std::cout << "[PASS] " << msg << "\n";
  }
}

Mat3 rotZ(double rad) {
  const double c = std::cos(rad);
  const double s = std::sin(rad);
  Mat3 R;
  R << c, -s, 0.0,
       s,  c, 0.0,
       0.0, 0.0, 1.0;
  return R;
}

void testDesiredAttitudeAndYawInvariance() {
  const Vec3 b3d = Vec3(0.25, -0.35, 0.90).normalized();
  const Mat3 R_tilt = expSO3(Vec3(0.3, -0.4, 0.0));

  bool all_so3 = true;
  bool all_align = true;
  bool all_zero_yaw_err = true;
  bool all_same_norm = true;
  double ref_norm = -1.0;

  // Sweep yaw angle across full [-180, 180] deg to verify zero yaw-coupling / no sign flip
  for (int deg = -180; deg <= 180; deg += 30) {
    const Mat3 R = R_tilt * rotZ(deg * M_PI / 180.0);
    const Mat3 R_d = So3GeometricController::constructDesiredAttitude(R, b3d);
    if (orthogonalityError(R_d) > 1e-13 || std::abs(R_d.determinant() - 1.0) > 1e-13) {
      all_so3 = false;
    }
    if ((R_d.col(2) - b3d).norm() > 1e-13) {
      all_align = false;
    }
    const Vec3 e_R = So3GeometricController::computeAttitudeError(R, R_d);
    if (std::abs(e_R(2)) > 1e-13) {
      all_zero_yaw_err = false;
    }
    if (ref_norm < 0.0) {
      ref_norm = e_R.norm();
    } else if (std::abs(e_R.norm() - ref_norm) > 1e-12) {
      all_same_norm = false;
    }
  }

  check(all_so3, "R_d stays strictly in SO(3) across full [-180, 180] deg yaw sweep");
  check(all_align, "R_d * e_3 == b_3d to machine precision");
  check(all_zero_yaw_err, "Yaw-relinquished e_R(2) == 0 identically across full yaw sweep");
  check(all_same_norm, "||e_R|| is strictly invariant to unbounded yaw rotation");
}

void testLyapunovKinematicsIdentity() {
  // Verify exact identity: d/dt Psi_SO3(R, R_d) == e_R^T * e_Omega
  const Mat3 R0 = expSO3(Vec3(0.35, -0.25, 1.4));
  const Vec3 omega(0.4, -0.6, 5.2); // High yaw spin 5.2 rad/s (~300 deg/s)

  const Vec3 b3d0 = Vec3(0.15, -0.2, 0.96).normalized();
  const Vec3 w_b3d(-0.3, 0.25, 0.0);
  const Vec3 b3d_dot = w_b3d.cross(b3d0);

  const Mat3 Rd0 = So3GeometricController::constructDesiredAttitude(R0, b3d0);
  const Vec3 omega_d = Rd0.transpose() * (b3d0.cross(b3d_dot));
  const Vec3 e_R = So3GeometricController::computeAttitudeError(R0, Rd0);
  const Vec3 e_Omega = So3GeometricController::computeAngularVelocityError(R0, omega, Rd0, omega_d);

  const double eps = 1e-7;
  const Mat3 R_p = R0 * expSO3(eps * omega);
  const Mat3 R_m = R0 * expSO3(-eps * omega);
  const Vec3 b3d_p = (b3d0 + eps * b3d_dot).normalized();
  const Vec3 b3d_m = (b3d0 - eps * b3d_dot).normalized();
  const Mat3 Rd_p = So3GeometricController::constructDesiredAttitude(R_p, b3d_p);
  const Mat3 Rd_m = So3GeometricController::constructDesiredAttitude(R_m, b3d_m);

  const double psi_dot_fd = (So3GeometricController::computeAttitudePsi(R_p, Rd_p) -
                             So3GeometricController::computeAttitudePsi(R_m, Rd_m)) / (2.0 * eps);
  const double psi_dot_exact = e_R.dot(e_Omega);

  std::cout << "  [info] psi_dot_fd=" << psi_dot_fd
            << ", e_R^T*e_Omega=" << psi_dot_exact << "\n";
  check(std::abs(psi_dot_fd - psi_dot_exact) < 1e-6,
        "Exact SO(3) Lyapunov kinematics: d/dt Psi_SO3 == e_R^T * e_Omega under 300 deg/s yaw spin");
}

void testHoverRotor4FailureSo3() {
  QuadrotorParams plant_params;
  So3ControlParams so3_params;
  QuadrotorPlant plant(plant_params);
  PidHoverController pid;
  So3GeometricController so3(so3_params);
  ControlAllocator alloc(plant_params);
  TrajectoryGenerator traj(LissajousShape::Hover);

  QuadrotorState state;
  const double dt = 0.001;
  const int steps = 25000;
  double sum_sq_post = 0.0;
  int cnt_post = 0;
  double max_omega3_deg = 0.0;
  double min_z_post = 1e9;
  bool diverged = false;

  for (int k = 0; k < steps; ++k) {
    const double t = k * dt;
    const auto ref = traj.sample(t);
    const bool fault = (t >= 10.0);

    AllocationResult res;
    if (!fault) {
      double f_cmd = 0.0;
      Vec3 M_cmd = Vec3::Zero();
      pid.compute(state, ref, dt, f_cmd, M_cmd);
      res = alloc.allocateFourRotors(f_cmd, M_cmd);
    } else {
      const auto out = so3.compute(state, ref);
      res = alloc.allocateThreeRotors(out.f_cmd, out.M_cmd(0), out.M_cmd(1));
    }
    plant.step(state, res.thrusts, fault, Vec3::Zero(), dt);

    if (fault) {
      min_z_post = std::min(min_z_post, state.x(2));
      max_omega3_deg = std::max(max_omega3_deg, std::abs(state.omega(2)) * 180.0 / M_PI);
      if (t >= 17.0) {
        sum_sq_post += (state.x - ref.x).squaredNorm();
        ++cnt_post;
      }
      if (!std::isfinite(state.x.norm()) || (state.x - ref.x).norm() > 10.0) {
        diverged = true;
        break;
      }
    }
  }

  const double steady_rmse = std::sqrt(sum_sq_post / std::max(1, cnt_post));
  std::cout << "  [info] SO(3) hover fault: steady_rmse=" << steady_rmse
            << " m, min_z=" << min_z_post
            << " m, max_|omega3|=" << max_omega3_deg << " deg/s\n";
  check(!diverged, "SO(3) hover under rotor-4 failure does not diverge");
  check(min_z_post > 1.0, "SO(3) hover retains safe altitude (> 1.0 m) after rotor-4 failure");
  check(steady_rmse < 0.15, "SO(3) hover steady position RMSE < 0.15 m");
}

} // namespace

int main() {
  testDesiredAttitudeAndYawInvariance();
  testLyapunovKinematicsIdentity();
  testHoverRotor4FailureSo3();

  if (g_failures == 0) {
    std::cout << "\nALL SO(3) CONTROLLER TESTS PASSED.\n";
    return 0;
  }
  std::cerr << "\n" << g_failures << " SO(3) TEST(S) FAILED.\n";
  return 1;
}
