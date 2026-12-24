#include "simha2025/control_allocator.hpp"
#include "simha2025/disturbances.hpp"
#include "simha2025/geometric_ftc_controller.hpp"
#include "simha2025/pid_hover_controller.hpp"
#include "simha2025/quadrotor_plant.hpp"
#include "simha2025/so3_math.hpp"
#include "simha2025/trajectory.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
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

void testSO3Math() {
  const Vec3 w(0.4, -1.2, 2.3);
  const Vec3 v(-0.7, 0.5, 1.1);
  check((hat(w) * v - w.cross(v)).norm() < 1e-14, "hat(w)*v == w x v");
  check((vee(hat(w)) - w).norm() < 1e-14, "vee(hat(w)) == w");

  for (double scale : {0.0, 1e-10, 1e-5, 0.3, 2.4, 3.14}) {
    const Vec3 phi = scale * Vec3(1.0, -2.0, 0.5).normalized();
    const Mat3 R = expSO3(phi);
    check(orthogonalityError(R) < 1e-13 && std::abs(R.determinant() - 1.0) < 1e-13,
          "expSO3 stays strictly in SO(3) at angle=" + std::to_string(scale));
  }

  const Mat3 R140 = rotX(140.0 * M_PI / 180.0);
  check(orthogonalityError(R140) < 1e-14 && std::abs(R140(2, 2) - std::cos(140.0 * M_PI / 180.0)) < 1e-14,
        "rotX(140 deg) matches paper R(0)");
}

void testAllocator() {
  QuadrotorParams p;
  ControlAllocator alloc(p);

  // 4-rotor exact round-trip inside unsaturated region
  const double f4 = 12.0;
  const Vec3 M4(0.3, -0.2, 0.02);
  const auto res4 = alloc.allocateFourRotors(f4, M4);
  check(!res4.saturated && std::abs(res4.f_actual - f4) < 1e-12 &&
            (res4.M_actual - M4).norm() < 1e-12,
        "4-rotor allocation exact invertibility");

  // 3-rotor exact round-trip with T4 === 0 inside unsaturated region
  const double f3 = 10.0;
  const double M1 = -0.35;
  const double M2 = 0.25;
  const auto res3 = alloc.allocateThreeRotors(f3, M1, M2);
  check(!res3.saturated && std::abs(res3.thrusts(3)) < 1e-15 &&
            std::abs(res3.f_actual - f3) < 1e-12 &&
            std::abs(res3.M_actual(0) - M1) < 1e-12 &&
            std::abs(res3.M_actual(1) - M2) < 1e-12,
        "3-rotor tricopter allocation exact invertibility with T4 == 0");

  // Saturation bounds strictly enforced
  const auto res_sat = alloc.allocateThreeRotors(0.0, 15.0, -15.0);
  bool in_bounds = true;
  for (int i = 0; i < 4; ++i) {
    if (res_sat.thrusts(i) < -1e-12 || res_sat.thrusts(i) > p.max_rotor_thrust + 1e-12) {
      in_bounds = false;
    }
  }
  check(in_bounds && res_sat.thrusts(3) == 0.0, "3-rotor thrusts clamped to [0, 20] N with T4 == 0");
}

void testSmoothSaturationAndLemmas() {
  SmoothSaturation sig{2.5, 3.2};
  bool sat_ok = true;
  for (double s : {-10.0, -3.0, -2.5, -1.0, 0.0, 1.0, 2.5, 3.0, 10.0}) {
    const double y = sig.eval(s);
    if (std::abs(s) <= sig.a && std::abs(y - s) > 1e-14) sat_ok = false;
    if (std::abs(y) > sig.b + 1e-12) sat_ok = false;
    if (s != 0.0 && s * y <= 0.0) sat_ok = false;

    // Finite-difference check on deriv1 & deriv2
    const double eps = 1e-6;
    const double fd1 = (sig.eval(s + eps) - sig.eval(s - eps)) / (2.0 * eps);
    const double fd2 = (sig.deriv1(s + eps) - sig.deriv1(s - eps)) / (2.0 * eps);
    if (std::abs(fd1 - sig.deriv1(s)) > 1e-5) sat_ok = false;
    if (std::abs(s) != sig.a && std::abs(fd2 - sig.deriv2(s)) > 1e-4) sat_ok = false;
  }
  check(sat_ok, "SmoothSaturation satisfies Definition 3.2.1 and analytic C^2 derivatives");

  // Lemma 3.1.1: ||e_q||^2 <= Psi <= 2*||e_q||^2 for all (q, q_d) with q_d^T q > -1
  bool lemma1_ok = true;
  const Vec3 q_d = Vec3(0.2, -0.3, 0.9).normalized();
  for (double deg : {1.0, 25.0, 75.0, 120.0, 140.0, 175.0}) {
    const Vec3 q = (rotX(deg * M_PI / 180.0) * q_d).normalized();
    const double psi = GeometricFtcController::reducedAttitudePsi(q, q_d);
    const Vec3 eq = GeometricFtcController::reducedAttitudeError(q, q_d);
    const double eq2 = eq.squaredNorm();
    if (!(eq2 - 1e-12 <= psi && psi <= 2.0 * eq2 + 1e-12)) {
      lemma1_ok = false;
    }
  }
  check(lemma1_ok, "Lemma 3.1.1: ||e_q||^2 <= Psi <= 2*||e_q||^2");

  // Lemma 3.1.2 / Eq. (18): d/dt Psi(q, q_d) == <d_1 Psi, q_dot - T(q, q_d) . q_d_dot>
  const Vec3 q0 = Vec3(0.3, -0.5, 0.8).normalized();
  const Vec3 qd0 = Vec3(-0.2, 0.4, 0.9).normalized();
  const Vec3 w_q(0.4, -0.3, 0.2);
  const Vec3 w_qd(-0.2, 0.5, 0.1);
  const Vec3 q_dot = w_q.cross(q0);
  const Vec3 qd_dot = w_qd.cross(qd0);
  const double eps = 1e-7;
  const Vec3 q_p = (q0 + eps * q_dot).normalized();
  const Vec3 q_m = (q0 - eps * q_dot).normalized();
  const Vec3 qd_p = (qd0 + eps * qd_dot).normalized();
  const Vec3 qd_m = (qd0 - eps * qd_dot).normalized();
  const double psi_dot_fd = (GeometricFtcController::reducedAttitudePsi(q_p, qd_p) -
                             GeometricFtcController::reducedAttitudePsi(q_m, qd_m)) / (2.0 * eps);
  const Vec3 eq0 = GeometricFtcController::reducedAttitudeError(q0, qd0);
  const Vec3 e_qdot = q_dot - GeometricFtcController::transportMap(q0, qd0, qd_dot);
  const double psi_dot_eq18 = eq0.dot(e_qdot);
  check(std::abs(psi_dot_fd - psi_dot_eq18) < 1e-6,
        "Lemma 3.1.2 / Eq. (18): d/dt Psi == <e_q, q_dot - T(q,q_d)*q_d_dot>");
}

void testNominalInvertedRecoveryRegression() {
  QuadrotorParams plant_params;
  GeometricControlParams ctrl_params;
  QuadrotorPlant plant(plant_params);
  GeometricFtcController ctrl(ctrl_params);
  ControlAllocator alloc(plant_params);
  TrajectoryGenerator traj(LissajousShape::Figure8);

  QuadrotorState state;
  state.x = Vec3(0.0, 0.0, 5.0);
  state.R = rotX(140.0 * M_PI / 180.0);

  const double dt = 0.001;
  const int steps = 15000;
  double max_ortho = 0.0;
  double sum_sq_steady = 0.0;
  int steady_cnt = 0;
  double final_psi = 2.0;

  for (int k = 0; k < steps; ++k) {
    const double t = k * dt;
    const auto ref = traj.sample(t);
    const auto out = ctrl.compute(state, ref);
    const auto res = alloc.allocateThreeRotors(out.f_cmd, out.M_cmd(0), out.M_cmd(1));
    plant.stepDirectWrench(state, out.f_proj, out.M_cmd(0), out.M_cmd(1),
                           res.thrusts, Vec3::Zero(), dt);

    max_ortho = std::max(max_ortho, orthogonalityError(state.R));
    if (t >= 6.0) {
      sum_sq_steady += (state.x - ref.x).squaredNorm();
      ++steady_cnt;
    }
    final_psi = out.psi;
  }

  const double steady_rmse = std::sqrt(sum_sq_steady / std::max(1, steady_cnt));
  std::cout << "  [info] nominal figure-8: steady_rmse=" << steady_rmse
            << " m, final_psi=" << final_psi << ", max_ortho=" << max_ortho << "\n";
  check(max_ortho < 1e-12, "SO(3) orthogonality preserved (< 1e-12) over 15 s high-spin flight");
  check(final_psi < 0.05, "Reduced attitude error Psi converges (< 0.05) from 140 deg inverted pose");
  check(steady_rmse < 0.25, "Nominal figure-8 steady position RMSE < 0.25 m");
}

void testHoverSuddenFaultRegression() {
  QuadrotorParams plant_params;
  GeometricControlParams ctrl_params;
  QuadrotorPlant plant(plant_params);
  PidHoverController pid;
  GeometricFtcController ftc(ctrl_params);
  ControlAllocator alloc(plant_params);
  TrajectoryGenerator traj(LissajousShape::Hover);

  QuadrotorState state;
  const double dt = 0.001;
  const int steps = 25000;
  double min_z_after_fault = 1e9;
  double final_z_err = 1e9;
  double final_omega3 = 0.0;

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
      const auto out = ftc.compute(state, ref);
      res = alloc.allocateThreeRotors(out.f_cmd, out.M_cmd(0), out.M_cmd(1));
    }
    plant.step(state, res.thrusts, fault, Vec3::Zero(), dt);

    if (fault) {
      min_z_after_fault = std::min(min_z_after_fault, state.x(2));
    }
    final_z_err = std::abs(state.x(2) - 2.0);
    final_omega3 = std::abs(state.omega(2));
  }

  std::cout << "  [info] hover fault: min_z=" << min_z_after_fault
            << " m, final_z_err=" << final_z_err
            << " m, |omega3|=" << final_omega3 * 180.0 / M_PI << " deg/s\n";
  check(min_z_after_fault > 0.3, "Hover stays safely airborne after sudden motor-4 failure at t=10 s");
  check(final_z_err < 0.1, "Hover recovers altitude to 2.0 m (+/-0.1 m) after motor-4 failure");
  check(final_omega3 > 0.5, "Uncontrolled yaw spins steadily under single-rotor failure as expected");
}

} // namespace

int main() {
  testSO3Math();
  testAllocator();
  testSmoothSaturationAndLemmas();
  testNominalInvertedRecoveryRegression();
  testHoverSuddenFaultRegression();

  if (g_failures == 0) {
    std::cout << "\nALL TESTS PASSED.\n";
    return 0;
  }
  std::cerr << "\n" << g_failures << " TEST(S) FAILED.\n";
  return 1;
}
