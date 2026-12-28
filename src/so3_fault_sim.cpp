#include "simha2025/control_allocator.hpp"
#include "simha2025/disturbances.hpp"
#include "simha2025/geometric_ftc_controller.hpp"
#include "simha2025/pid_hover_controller.hpp"
#include "simha2025/quadrotor_plant.hpp"
#include "simha2025/so3_geometric_controller.hpp"
#include "simha2025/so3_math.hpp"
#include "simha2025/trajectory.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using namespace simha2025;

namespace {

struct EvalSummary {
  std::string scenario;
  std::string controller;
  std::string thrust_mode;
  double rmse_pos_post_fault = 0.0; // Entire post-fault window
  double rmse_pos_steady = 0.0;     // Steady window (t>=17s hover, t>=5s traj)
  double max_pos_err = 0.0;
  double max_tilt_deg = 0.0;        // Max angle between b3 and e3
  double final_psi = 0.0;
  double max_omega3_deg = 0.0;
  double final_omega3_deg = 0.0;
  double min_z = 0.0;
  double final_z = 0.0;
  double end_t = 0.0;
  double max_ortho_err = 0.0;
  double sat_ratio = 0.0;
  bool diverged = false;
};

enum class CtrlKind { SO3, S2_Simha };

EvalSummary runHoverScenario(const std::string& name,
                             CtrlKind kind,
                             double max_rotor_thrust,
                             bool attitude_only_descent,
                             double fault_tilt_kick_deg,
                             const fs::path& csv_path) {
  QuadrotorParams plant_params;
  plant_params.max_rotor_thrust = max_rotor_thrust;
  So3ControlParams so3_params;
  GeometricControlParams s2_params;

  QuadrotorPlant plant(plant_params);
  PidHoverController pid;
  So3GeometricController so3(so3_params);
  GeometricFtcController s2(s2_params);
  ControlAllocator alloc(plant_params);
  TrajectoryGenerator traj(LissajousShape::Hover);

  QuadrotorState state;
  const double dt = 0.001;
  const double duration = 40.0;
  const double fault_t = 10.0;
  const int steps = static_cast<int>(std::round(duration / dt));

  fs::create_directories(csv_path.parent_path());
  std::ofstream ofs(csv_path);
  ofs << std::fixed << std::setprecision(6);
  ofs << "t,x,y,z,xd,yd,zd,ex,ey,ez,psi,eR1,eR2,eR3,eW1,eW2,eW3,"
      << "wx,wy,wz,roll,pitch,yaw,yaw_unwrapped,f_cmd,f_act,M1,M2,M3,T1,T2,T3,T4,ortho_err\n";

  EvalSummary s;
  s.scenario = name;
  s.controller = (kind == CtrlKind::SO3) ? "SO(3) e_R/e_Omega" : "Simha S^2 (existing)";
  s.thrust_mode = attitude_only_descent
                      ? "Low-thrust hardware-like (4.3N/rotor, att-only)"
                      : "Physical 3-rotor (20N/rotor)";

  double sum_sq_post = 0.0;
  int cnt_post = 0;
  double sum_sq_steady = 0.0;
  int cnt_steady = 0;
  int sat_cnt = 0;
  int post_steps = 0;
  double min_z = 1e9;
  double prev_yaw = 0.0;
  double yaw_unwrapped = 0.0;
  bool kick_applied = false;

  for (int k = 0; k <= steps; ++k) {
    const double t = k * dt;
    const auto ref = traj.sample(t);
    const bool fault = (t >= fault_t);

    if (fault && !kick_applied && fault_tilt_kick_deg > 0.0) {
      state.R = projectSO3(state.R * rotX(fault_tilt_kick_deg * M_PI / 180.0));
      kick_applied = true;
    }

    double f_cmd = 0.0;
    Vec3 M_cmd = Vec3::Zero();
    double psi = 0.0;
    Vec3 e_R = Vec3::Zero();
    Vec3 e_W = Vec3::Zero();
    AllocationResult res;

    if (!fault) {
      pid.compute(state, ref, dt, f_cmd, M_cmd);
      res = alloc.allocateFourRotors(f_cmd, M_cmd);
      psi = So3GeometricController::computeAttitudePsi(state.R, Mat3::Identity());
    } else if (attitude_only_descent) {
      // Hardware-like Parrot Rolling Spider mode: 2*T_max < mg cannot hold altitude,
      // so track level reduced attitude (b_3d = e_3, Omega_d = 0) with maximum safe thrust
      // while allowing a controlled, upright soft landing (matching paper Figs. 21b-23b).
      const Mat3 R_d = So3GeometricController::constructDesiredAttitude(state.R, Vec3::UnitZ());
      e_R = So3GeometricController::computeAttitudeError(state.R, R_d);
      e_W = state.omega;
      psi = So3GeometricController::computeAttitudePsi(state.R, R_d);
      const Mat3 J0 = so3_params.J0_diag.asDiagonal();
      const Vec3 M_full = -so3_params.k_R * e_R - so3_params.k_Omega * e_W
                          + state.omega.cross(J0 * state.omega);
      f_cmd = 0.85 * 2.0 * max_rotor_thrust; // Keep 15% torque headroom below 2*T_max for attitude stabilization
      M_cmd = Vec3(std::clamp(M_full(0), -so3_params.max_torque, so3_params.max_torque),
                   std::clamp(M_full(1), -so3_params.max_torque, so3_params.max_torque),
                   0.0);
      res = alloc.allocateThreeRotors(f_cmd, M_cmd(0), M_cmd(1));
    } else if (kind == CtrlKind::SO3) {
      const auto out = so3.compute(state, ref);
      f_cmd = out.f_cmd;
      M_cmd = out.M_cmd;
      psi = out.psi_so3;
      e_R = out.e_R;
      e_W = out.e_Omega;
      res = alloc.allocateThreeRotors(f_cmd, M_cmd(0), M_cmd(1));
    } else {
      const auto out = s2.compute(state, ref);
      f_cmd = out.f_cmd;
      M_cmd = out.M_cmd;
      psi = out.psi;
      e_R = out.e_q;
      e_W = Vec3(out.e_omega(0), out.e_omega(1), 0.0);
      res = alloc.allocateThreeRotors(f_cmd, M_cmd(0), M_cmd(1));
    }

    const Vec3 ex = state.x - ref.x;
    const double ex_norm = ex.norm();
    const Vec3 rpy = rotationToRPY(state.R);
    const double ortho = orthogonalityError(state.R);
    const double tilt_deg = std::acos(std::clamp(state.R(2, 2), -1.0, 1.0)) * 180.0 / M_PI;

    double dyaw = rpy(2) - prev_yaw;
    while (dyaw > M_PI) dyaw -= 2.0 * M_PI;
    while (dyaw < -M_PI) dyaw += 2.0 * M_PI;
    yaw_unwrapped += dyaw;
    prev_yaw = rpy(2);

    if (fault) {
      ++post_steps;
      sum_sq_post += ex_norm * ex_norm;
      ++cnt_post;
      if (t >= 17.0) {
        sum_sq_steady += ex_norm * ex_norm;
        ++cnt_steady;
      }
      s.max_pos_err = std::max(s.max_pos_err, ex_norm);
      s.max_tilt_deg = std::max(s.max_tilt_deg, tilt_deg);
      s.max_omega3_deg = std::max(s.max_omega3_deg, std::abs(state.omega(2)) * 180.0 / M_PI);
      min_z = std::min(min_z, state.x(2));
      if (res.saturated) ++sat_cnt;
    }
    s.max_ortho_err = std::max(s.max_ortho_err, ortho);
    s.final_psi = psi;
    s.final_omega3_deg = std::abs(state.omega(2)) * 180.0 / M_PI;
    s.final_z = state.x(2);
    s.end_t = t;

    if (k % 10 == 0 || k == steps) {
      ofs << t << ','
          << state.x(0) << ',' << state.x(1) << ',' << state.x(2) << ','
          << ref.x(0) << ',' << ref.x(1) << ',' << ref.x(2) << ','
          << ex(0) << ',' << ex(1) << ',' << ex(2) << ',' << psi << ','
          << e_R(0) << ',' << e_R(1) << ',' << e_R(2) << ','
          << e_W(0) << ',' << e_W(1) << ',' << e_W(2) << ','
          << state.omega(0) << ',' << state.omega(1) << ',' << state.omega(2) << ','
          << rpy(0) << ',' << rpy(1) << ',' << rpy(2) << ',' << yaw_unwrapped << ','
          << f_cmd << ',' << res.f_actual << ','
          << res.M_actual(0) << ',' << res.M_actual(1) << ',' << res.M_actual(2) << ','
          << res.thrusts(0) << ',' << res.thrusts(1) << ',' << res.thrusts(2) << ',' << res.thrusts(3) << ','
          << ortho << '\n';
    }

    if (!std::isfinite(state.x.norm()) || state.x.norm() > 1e3) {
      s.diverged = true;
      break;
    }

    if (attitude_only_descent && fault && state.x(2) <= 0.0 && state.v(2) < 0.0) {
      s.final_z = 0.0;
      break;
    }

    if (k < steps) {
      plant.step(state, res.thrusts, fault, Vec3::Zero(), dt);
    }
  }

  s.rmse_pos_post_fault = std::sqrt(sum_sq_post / std::max(1, cnt_post));
  s.rmse_pos_steady = (cnt_steady > 0) ? std::sqrt(sum_sq_steady / cnt_steady) : s.rmse_pos_post_fault;
  s.min_z = (min_z < 1e8) ? min_z : 0.0;
  s.sat_ratio = static_cast<double>(sat_cnt) / std::max(1, post_steps);
  if (!attitude_only_descent && (s.max_pos_err > 5.0 || s.final_psi > 0.5)) {
    s.diverged = true;
  }
  if (attitude_only_descent && s.max_tilt_deg > 20.0) {
    s.diverged = true;
  }
  return s;
}

EvalSummary runFigure8Scenario(const std::string& name,
                               CtrlKind kind,
                               DisturbanceType dist_type,
                               double init_roll_deg,
                               double init_omega3_rad,
                               bool use_physical_allocator,
                               const fs::path& csv_path) {
  QuadrotorParams plant_params;
  So3ControlParams so3_params;
  GeometricControlParams s2_params;

  QuadrotorPlant plant(plant_params);
  So3GeometricController so3(so3_params);
  GeometricFtcController s2(s2_params);
  ControlAllocator alloc(plant_params);
  TrajectoryGenerator traj(LissajousShape::Figure8);

  SinusoidalDisturbanceParams sin_p;
  StochasticDisturbanceParams sto_p;
  DisturbanceModel dist(dist_type, sin_p, sto_p);

  QuadrotorState state;
  if (init_roll_deg > 90.0) {
    state.x = Vec3(0.0, 0.0, 5.0);
    state.R = rotX(init_roll_deg * M_PI / 180.0);
  } else {
    const auto r0 = traj.sample(0.0);
    state.x = r0.x;
    state.v = r0.v;
    state.R = rotX(init_roll_deg * M_PI / 180.0);
  }
  state.omega = Vec3(0.0, 0.0, init_omega3_rad);

  const double dt = 0.001;
  const double duration = 15.0;
  const int steps = static_cast<int>(std::round(duration / dt));

  fs::create_directories(csv_path.parent_path());
  std::ofstream ofs(csv_path);
  ofs << std::fixed << std::setprecision(6);
  ofs << "t,x,y,z,xd,yd,zd,ex,ey,ez,psi,eR1,eR2,eR3,eW1,eW2,eW3,"
      << "wx,wy,wz,roll,pitch,yaw,yaw_unwrapped,f_cmd,f_act,M1,M2,M3,T1,T2,T3,T4,ortho_err\n";

  EvalSummary s;
  s.scenario = name;
  s.controller = (kind == CtrlKind::SO3) ? "SO(3) e_R/e_Omega" : "Simha S^2 (existing)";
  s.thrust_mode = use_physical_allocator ? "Physical 3-rotor [0,20]N"
                                         : "Direct wrench (repo baseline)";

  double sum_sq_all = 0.0;
  int cnt_all = 0;
  double sum_sq_steady = 0.0;
  int cnt_steady = 0;
  int sat_cnt = 0;
  double min_z = 1e9;
  double prev_yaw = rotationToRPY(state.R)(2);
  double yaw_unwrapped = prev_yaw;

  for (int k = 0; k <= steps; ++k) {
    const double t = k * dt;
    const auto ref = traj.sample(t);
    const Vec3 dist_f = (k == 0) ? dist.currentForce(t, state.v)
                                 : dist.step(t, dt, state.v);

    double f_proj = 0.0;
    double f_cmd = 0.0;
    Vec3 M_cmd = Vec3::Zero();
    double psi = 0.0;
    Vec3 e_R = Vec3::Zero();
    Vec3 e_W = Vec3::Zero();

    if (kind == CtrlKind::SO3) {
      const auto out = so3.compute(state, ref);
      f_proj = out.f_proj;
      f_cmd = out.f_cmd;
      M_cmd = out.M_cmd;
      psi = out.psi_so3;
      e_R = out.e_R;
      e_W = out.e_Omega;
    } else {
      const auto out = s2.compute(state, ref);
      f_proj = out.f_proj;
      f_cmd = out.f_cmd;
      M_cmd = out.M_cmd;
      psi = out.psi;
      e_R = out.e_q;
      e_W = Vec3(out.e_omega(0), out.e_omega(1), 0.0);
    }

    const auto res = alloc.allocateThreeRotors(f_cmd, M_cmd(0), M_cmd(1));

    const Vec3 ex = state.x - ref.x;
    const double ex_norm = ex.norm();
    const Vec3 rpy = rotationToRPY(state.R);
    const double ortho = orthogonalityError(state.R);
    const double tilt_deg = std::acos(std::clamp(state.R(2, 2), -1.0, 1.0)) * 180.0 / M_PI;

    double dyaw = rpy(2) - prev_yaw;
    while (dyaw > M_PI) dyaw -= 2.0 * M_PI;
    while (dyaw < -M_PI) dyaw += 2.0 * M_PI;
    yaw_unwrapped += dyaw;
    prev_yaw = rpy(2);

    sum_sq_all += ex_norm * ex_norm;
    ++cnt_all;
    if (t >= 5.0) {
      sum_sq_steady += ex_norm * ex_norm;
      ++cnt_steady;
      s.max_tilt_deg = std::max(s.max_tilt_deg, tilt_deg);
    }
    s.max_pos_err = std::max(s.max_pos_err, ex_norm);
    s.max_omega3_deg = std::max(s.max_omega3_deg, std::abs(state.omega(2)) * 180.0 / M_PI);
    s.max_ortho_err = std::max(s.max_ortho_err, ortho);
    min_z = std::min(min_z, state.x(2));
    if (res.saturated) ++sat_cnt;
    s.final_psi = psi;
    s.final_omega3_deg = std::abs(state.omega(2)) * 180.0 / M_PI;
    s.final_z = state.x(2);
    s.end_t = t;

    if (k % 10 == 0 || k == steps) {
      ofs << t << ','
          << state.x(0) << ',' << state.x(1) << ',' << state.x(2) << ','
          << ref.x(0) << ',' << ref.x(1) << ',' << ref.x(2) << ','
          << ex(0) << ',' << ex(1) << ',' << ex(2) << ',' << psi << ','
          << e_R(0) << ',' << e_R(1) << ',' << e_R(2) << ','
          << e_W(0) << ',' << e_W(1) << ',' << e_W(2) << ','
          << state.omega(0) << ',' << state.omega(1) << ',' << state.omega(2) << ','
          << rpy(0) << ',' << rpy(1) << ',' << rpy(2) << ',' << yaw_unwrapped << ','
          << f_cmd << ',' << res.f_actual << ','
          << res.M_actual(0) << ',' << res.M_actual(1) << ',' << res.M_actual(2) << ','
          << res.thrusts(0) << ',' << res.thrusts(1) << ',' << res.thrusts(2) << ',' << res.thrusts(3) << ','
          << ortho << '\n';
    }

    if (!std::isfinite(state.x.norm()) || state.x.norm() > 1e3) {
      s.diverged = true;
      break;
    }

    if (k < steps) {
      if (use_physical_allocator) {
        plant.step(state, res.thrusts, true, dist_f, dt);
      } else {
        plant.stepDirectWrench(state, f_proj, M_cmd(0), M_cmd(1), res.thrusts, dist_f, dt);
      }
    }
  }

  s.rmse_pos_post_fault = std::sqrt(sum_sq_all / std::max(1, cnt_all));
  s.rmse_pos_steady = std::sqrt(sum_sq_steady / std::max(1, cnt_steady));
  s.min_z = min_z;
  s.sat_ratio = static_cast<double>(sat_cnt) / std::max(1, cnt_all);
  if (s.rmse_pos_steady > 1.0 || s.final_psi > 0.5) {
    s.diverged = true;
  }
  return s;
}

void writeSummaryJson(const std::vector<EvalSummary>& rows, const fs::path& path) {
  fs::create_directories(path.parent_path());
  std::ofstream ofs(path);
  ofs << std::fixed << std::setprecision(6);
  ofs << "[\n";
  for (size_t i = 0; i < rows.size(); ++i) {
    const auto& r = rows[i];
    ofs << "  {\n"
        << "    \"scenario\": \"" << r.scenario << "\",\n"
        << "    \"controller\": \"" << r.controller << "\",\n"
        << "    \"thrust_mode\": \"" << r.thrust_mode << "\",\n"
        << "    \"rmse_pos_post_fault\": " << r.rmse_pos_post_fault << ",\n"
        << "    \"rmse_pos_steady\": " << r.rmse_pos_steady << ",\n"
        << "    \"max_pos_err\": " << r.max_pos_err << ",\n"
        << "    \"max_tilt_deg\": " << r.max_tilt_deg << ",\n"
        << "    \"final_psi\": " << r.final_psi << ",\n"
        << "    \"max_omega3_deg\": " << r.max_omega3_deg << ",\n"
        << "    \"final_omega3_deg\": " << r.final_omega3_deg << ",\n"
        << "    \"min_z\": " << r.min_z << ",\n"
        << "    \"final_z\": " << r.final_z << ",\n"
        << "    \"end_t\": " << r.end_t << ",\n"
        << "    \"max_ortho_err\": " << std::scientific << r.max_ortho_err << std::fixed << ",\n"
        << "    \"sat_ratio\": " << r.sat_ratio << ",\n"
        << "    \"diverged\": " << (r.diverged ? "true" : "false") << "\n"
        << "  }" << (i + 1 < rows.size() ? "," : "") << "\n";
  }
  ofs << "]\n";
}

} // namespace

int main(int argc, char** argv) {
  fs::path out_dir = (argc >= 2) ? fs::path(argv[1]) : fs::path("results/so3_eval");
  fs::create_directories(out_dir);

  std::vector<EvalSummary> rows;

  // [A] Hover with sudden Rotor-4 failure at t=10 s (paper Fig. 18, simulation holds position)
  rows.push_back(runHoverScenario("hover_fault_so3", CtrlKind::SO3, 20.0, false, 0.0,
                                  out_dir / "hover_fault_so3.csv"));
  rows.push_back(runHoverScenario("hover_fault_s2", CtrlKind::S2_Simha, 20.0, false, 0.0,
                                  out_dir / "hover_fault_s2.csv"));

  // [B] Hardware-like Rolling Spider emulation (2*T_max = 8.6N < mg = 9.81N, attitude-only controlled descent)
  rows.push_back(runHoverScenario("hover_lowthrust_descent_so3", CtrlKind::SO3, 4.3, true, 0.0,
                                  out_dir / "hover_lowthrust_descent_so3.csv"));

  // [C] 140-deg inverted recovery + Figure-8 (repo baseline stepDirectWrench, paper Figs. 4-7)
  rows.push_back(runFigure8Scenario("fig8_inverted_wrench_so3", CtrlKind::SO3,
                                    DisturbanceType::None, 140.0, 0.0, false,
                                    out_dir / "fig8_inverted_wrench_so3.csv"));
  rows.push_back(runFigure8Scenario("fig8_inverted_wrench_s2", CtrlKind::S2_Simha,
                                    DisturbanceType::None, 140.0, 0.0, false,
                                    out_dir / "fig8_inverted_wrench_s2.csv"));

  // [D] 140-deg inverted + sinusoidal disturbance A=[0,3,1] N (repo baseline stepDirectWrench, Figs. 10-13)
  rows.push_back(runFigure8Scenario("fig8_sinusoid_wrench_so3", CtrlKind::SO3,
                                    DisturbanceType::Sinusoidal, 140.0, 0.0, false,
                                    out_dir / "fig8_sinusoid_wrench_so3.csv"));
  rows.push_back(runFigure8Scenario("fig8_sinusoid_wrench_s2", CtrlKind::S2_Simha,
                                    DisturbanceType::Sinusoidal, 140.0, 0.0, false,
                                    out_dir / "fig8_sinusoid_wrench_s2.csv"));

  // [E] Physical 3-rotor [0,20]N upright Figure-8 with pre-spun yaw (Omega_3(0)=10 rad/s, testing paper remark)
  rows.push_back(runFigure8Scenario("fig8_upright_phys_spin_so3", CtrlKind::SO3,
                                    DisturbanceType::None, 0.0, 10.0, true,
                                    out_dir / "fig8_upright_phys_spin_so3.csv"));

  // [F] Physical 3-rotor [0,20]N 140-deg inverted without spin-up (explicitly documents unilateral T2>=0 limit)
  rows.push_back(runFigure8Scenario("fig8_inverted_phys_so3", CtrlKind::SO3,
                                    DisturbanceType::None, 140.0, 0.0, true,
                                    out_dir / "fig8_inverted_phys_so3.csv"));

  writeSummaryJson(rows, out_dir / "so3_metrics_summary.json");

  std::cout << std::left << std::setw(30) << "Scenario"
            << std::setw(22) << "Controller"
            << std::right << std::setw(10) << "PostRMSE"
            << std::setw(10) << "StdRMSE"
            << std::setw(11) << "MaxW3[d/s]"
            << std::setw(9) << "MaxTilt"
            << std::setw(8) << "EndT"
            << std::setw(10) << "Diverged" << "\n";
  std::cout << std::string(110, '-') << "\n";
  for (const auto& r : rows) {
    std::cout << std::left << std::setw(30) << r.scenario
              << std::setw(22) << r.controller
              << std::right << std::fixed << std::setprecision(4)
              << std::setw(10) << r.rmse_pos_post_fault
              << std::setw(10) << r.rmse_pos_steady
              << std::setprecision(1)
              << std::setw(11) << r.max_omega3_deg
              << std::setw(9) << r.max_tilt_deg
              << std::setprecision(2)
              << std::setw(8) << r.end_t
              << std::setw(10) << (r.diverged ? "YES" : "NO") << "\n";
  }
  return 0;
}
