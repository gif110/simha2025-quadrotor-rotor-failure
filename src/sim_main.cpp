#include "simha2025/control_allocator.hpp"
#include "simha2025/disturbances.hpp"
#include "simha2025/geometric_ftc_controller.hpp"
#include "simha2025/pid_hover_controller.hpp"
#include "simha2025/quadrotor_plant.hpp"
#include "simha2025/so3_math.hpp"
#include "simha2025/trajectory.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using namespace simha2025;

namespace {

struct CliOptions {
  std::string scenario = "all";
  std::string out_dir = "results";
  double dt = 0.001;          // Plant integration step [s]
  double ctrl_hz = 1000.0;    // Controller update rate [Hz] (1000 = sync with 1 ms plant)
  int log_stride = 10;        // Log every N plant steps (10 => 100 Hz CSV output)
  int mc_trials = 30;         // Monte Carlo trials (paper uses 30)
  unsigned int seed = 2025;
  RealismConfig realism;
};

struct RunMetrics {
  std::string name;
  double rmse_pos_total = 0.0;
  double rmse_pos_steady = 0.0; // after t >= 5.0 s (or t >= 15.0 s for hover)
  double max_pos_err = 0.0;
  double final_pos_err = 0.0;
  double final_psi = 0.0;
  double settling_time = -1.0;  // first time ||e_x|| stays < 0.15 m
  double max_ortho_err = 0.0;
  double max_thrust = 0.0;
  double min_active_thrust = 1e9;
  double sat_ratio = 0.0;
  double max_omega3_deg = 0.0;
};

QuadrotorState makeInvertedInitialState() {
  QuadrotorState s;
  s.x = Vec3(0.0, 0.0, 5.0);
  s.v = Vec3::Zero();
  s.R = rotX(140.0 * M_PI / 180.0);
  s.omega = Vec3::Zero();
  return s;
}

QuadrotorState applyMeasurementNoise(const QuadrotorState& true_state,
                                     const RealismConfig& realism,
                                     std::mt19937& rng) {
  if (realism.noise_pos <= 0.0 && realism.noise_vel <= 0.0 && realism.noise_omega <= 0.0) {
    return true_state;
  }
  std::normal_distribution<double> n(0.0, 1.0);
  QuadrotorState meas = true_state;
  for (int i = 0; i < 3; ++i) {
    if (realism.noise_pos > 0.0) meas.x(i) += realism.noise_pos * n(rng);
    if (realism.noise_vel > 0.0) meas.v(i) += realism.noise_vel * n(rng);
    if (realism.noise_omega > 0.0) meas.omega(i) += realism.noise_omega * n(rng);
  }
  return meas;
}

RunMetrics runTrajectorySim(const std::string& run_name,
                            LissajousShape shape,
                            DisturbanceType dist_type,
                            const QuadrotorParams& plant_params,
                            const GeometricControlParams& ctrl_params,
                            const CliOptions& opt,
                            const fs::path& csv_path,
                            double duration_s,
                            unsigned int dist_seed,
                            bool write_csv) {
  QuadrotorPlant plant(plant_params, opt.realism);
  GeometricFtcController ctrl(ctrl_params);
  ControlAllocator alloc(plant_params);
  TrajectoryGenerator traj(shape);

  SinusoidalDisturbanceParams sin_p;
  StochasticDisturbanceParams sto_p;
  sto_p.seed = dist_seed;
  DisturbanceModel dist(dist_type, sin_p, sto_p);

  QuadrotorState state = makeInvertedInitialState();
  std::mt19937 noise_rng(opt.realism.noise_seed + dist_seed);

  std::ofstream ofs;
  if (write_csv) {
    fs::create_directories(csv_path.parent_path());
    ofs.open(csv_path);
    ofs << std::fixed << std::setprecision(6);
    ofs << "t,x,y,z,xd,yd,zd,ex,ey,ez,vx,vy,vz,psi,"
        << "wx,wy,wz,roll,pitch,yaw,yaw_unwrapped,"
        << "f_cmd,f_act,M1_cmd,M2_cmd,M3_cmd,M1_act,M2_act,M3_act,"
        << "T1,T2,T3,T4,dx,dy,dz,ortho_err,"
        << "R00,R01,R02,R10,R11,R12,R20,R21,R22\n";
  }

  const int total_steps = static_cast<int>(std::round(duration_s / opt.dt));
  const int ctrl_stride = std::max(1, static_cast<int>(std::round((1.0 / opt.ctrl_hz) / opt.dt)));

  RunMetrics m;
  m.name = run_name;
  double sum_sq_all = 0.0;
  int count_all = 0;
  double sum_sq_steady = 0.0;
  int count_steady = 0;
  int sat_count = 0;
  double last_above_thresh_t = 0.0;

  double prev_yaw = rotationToRPY(state.R)(2);
  double yaw_unwrapped = prev_yaw;

  GeometricControlOutput ctrl_out;
  AllocationResult alloc_res;

  for (int step = 0; step <= total_steps; ++step) {
    const double t = step * opt.dt;
    const TrajectoryReference ref = traj.sample(t);

    if (step % ctrl_stride == 0) {
      const QuadrotorState meas = applyMeasurementNoise(state, opt.realism, noise_rng);
      ctrl_out = ctrl.compute(meas, ref);
      alloc_res = alloc.allocateThreeRotors(ctrl_out.f_cmd, ctrl_out.M_cmd(0), ctrl_out.M_cmd(1));
    }

    const Vec3 dist_force = (step == 0) ? dist.currentForce(t, state.v)
                                        : dist.step(t, opt.dt, state.v);

    const Vec3 ex = state.x - ref.x;
    const double ex_norm = ex.norm();
    const double ortho = orthogonalityError(state.R);
    const Vec3 rpy = rotationToRPY(state.R);

    double dyaw = rpy(2) - prev_yaw;
    while (dyaw > M_PI) dyaw -= 2.0 * M_PI;
    while (dyaw < -M_PI) dyaw += 2.0 * M_PI;
    yaw_unwrapped += dyaw;
    prev_yaw = rpy(2);

    sum_sq_all += ex_norm * ex_norm;
    ++count_all;
    if (t >= 5.0) {
      sum_sq_steady += ex_norm * ex_norm;
      ++count_steady;
    }
    m.max_pos_err = std::max(m.max_pos_err, ex_norm);
    m.max_ortho_err = std::max(m.max_ortho_err, ortho);
    m.max_omega3_deg = std::max(m.max_omega3_deg, std::abs(state.omega(2)) * 180.0 / M_PI);
    for (int i = 0; i < 3; ++i) {
      m.max_thrust = std::max(m.max_thrust, alloc_res.thrusts(i));
      m.min_active_thrust = std::min(m.min_active_thrust, alloc_res.thrusts(i));
    }
    if (alloc_res.saturated) ++sat_count;
    if (ex_norm > 0.15) last_above_thresh_t = t;
    m.final_pos_err = ex_norm;
    m.final_psi = ctrl_out.psi;

    if (write_csv && (step % opt.log_stride == 0 || step == total_steps)) {
      ofs << t << ','
          << state.x(0) << ',' << state.x(1) << ',' << state.x(2) << ','
          << ref.x(0) << ',' << ref.x(1) << ',' << ref.x(2) << ','
          << ex(0) << ',' << ex(1) << ',' << ex(2) << ','
          << state.v(0) << ',' << state.v(1) << ',' << state.v(2) << ','
          << ctrl_out.psi << ','
          << state.omega(0) << ',' << state.omega(1) << ',' << state.omega(2) << ','
          << rpy(0) << ',' << rpy(1) << ',' << rpy(2) << ',' << yaw_unwrapped << ','
          << ctrl_out.f_cmd << ',' << alloc_res.f_actual << ','
          << ctrl_out.M_cmd(0) << ',' << ctrl_out.M_cmd(1) << ',' << ctrl_out.M_cmd(2) << ','
          << alloc_res.M_actual(0) << ',' << alloc_res.M_actual(1) << ',' << alloc_res.M_actual(2) << ','
          << alloc_res.thrusts(0) << ',' << alloc_res.thrusts(1) << ','
          << alloc_res.thrusts(2) << ',' << alloc_res.thrusts(3) << ','
          << dist_force(0) << ',' << dist_force(1) << ',' << dist_force(2) << ','
          << ortho << ','
          << state.R(0,0) << ',' << state.R(0,1) << ',' << state.R(0,2) << ','
          << state.R(1,0) << ',' << state.R(1,1) << ',' << state.R(1,2) << ','
          << state.R(2,0) << ',' << state.R(2,1) << ',' << state.R(2,2) << '\n';
    }

    if (step < total_steps) {
      plant.stepDirectWrench(state, ctrl_out.f_proj, ctrl_out.M_cmd(0), ctrl_out.M_cmd(1),
                             alloc_res.thrusts, dist_force, opt.dt);
    }
  }

  m.rmse_pos_total = std::sqrt(sum_sq_all / std::max(1, count_all));
  m.rmse_pos_steady = std::sqrt(sum_sq_steady / std::max(1, count_steady));
  m.sat_ratio = static_cast<double>(sat_count) / std::max(1, count_all);
  m.settling_time = (last_above_thresh_t < duration_s - 0.5) ? last_above_thresh_t : -1.0;
  return m;
}

RunMetrics runHoverFaultSim(const QuadrotorParams& plant_params,
                            const GeometricControlParams& ctrl_params,
                            const CliOptions& opt,
                            const fs::path& csv_path) {
  QuadrotorPlant plant(plant_params, opt.realism);
  PidHoverController pid;
  GeometricFtcController ftc(ctrl_params);
  ControlAllocator alloc(plant_params);
  TrajectoryGenerator traj(LissajousShape::Hover);

  QuadrotorState state;
  state.x = Vec3(0.0, 0.0, 0.0);
  state.v = Vec3::Zero();
  state.R = Mat3::Identity();
  state.omega = Vec3::Zero();

  std::mt19937 noise_rng(opt.realism.noise_seed + 999);

  fs::create_directories(csv_path.parent_path());
  std::ofstream ofs(csv_path);
  ofs << std::fixed << std::setprecision(6);
  ofs << "t,x,y,z,xd,yd,zd,ex,ey,ez,psi,wx,wy,wz,roll,pitch,yaw,yaw_unwrapped,"
      << "f_cmd,f_act,M1_act,M2_act,M3_act,T1,T2,T3,T4,fault_active,ftc_active,ortho_err\n";

  const double duration_s = 25.0;
  const double fault_time = 10.0;
  // Optional brief fault-detection latency (default 0.0 s in paper, or 0.15 s for realistic dip)
  const double switch_time = fault_time + opt.realism.fault_delay;
  const int total_steps = static_cast<int>(std::round(duration_s / opt.dt));
  const int ctrl_stride = std::max(1, static_cast<int>(std::round((1.0 / opt.ctrl_hz) / opt.dt)));
  const double ctrl_dt = ctrl_stride * opt.dt;

  RunMetrics m;
  m.name = "hover_fault";
  double sum_sq_all = 0.0;
  int count_all = 0;
  double sum_sq_steady = 0.0;
  int count_steady = 0;
  int sat_count = 0;

  double prev_yaw = 0.0;
  double yaw_unwrapped = 0.0;

  double f_cmd = 0.0;
  Vec3 M_cmd = Vec3::Zero();
  double psi_val = 0.0;
  AllocationResult alloc_res;

  for (int step = 0; step <= total_steps; ++step) {
    const double t = step * opt.dt;
    const TrajectoryReference ref = traj.sample(t);
    const bool fault_active = (t >= fault_time);
    const bool ftc_active = (t >= switch_time);

    if (step % ctrl_stride == 0) {
      const QuadrotorState meas = applyMeasurementNoise(state, opt.realism, noise_rng);
      if (!ftc_active) {
        pid.compute(meas, ref, ctrl_dt, f_cmd, M_cmd);
        alloc_res = alloc.allocateFourRotors(f_cmd, M_cmd);
        psi_val = GeometricFtcController::reducedAttitudePsi(meas.R.col(2), Vec3::UnitZ());
      } else {
        const GeometricControlOutput out = ftc.compute(meas, ref);
        f_cmd = out.f_cmd;
        M_cmd = out.M_cmd;
        psi_val = out.psi;
        alloc_res = alloc.allocateThreeRotors(f_cmd, M_cmd(0), M_cmd(1));
      }
      if (fault_active) {
        alloc_res.thrusts(3) = 0.0;
        alloc.thrustsToWrench(alloc_res.thrusts, true, alloc_res.f_actual, alloc_res.M_actual);
      }
    }

    const Vec3 ex = state.x - ref.x;
    const double ex_norm = ex.norm();
    const double ortho = orthogonalityError(state.R);
    const Vec3 rpy = rotationToRPY(state.R);

    double dyaw = rpy(2) - prev_yaw;
    while (dyaw > M_PI) dyaw -= 2.0 * M_PI;
    while (dyaw < -M_PI) dyaw += 2.0 * M_PI;
    yaw_unwrapped += dyaw;
    prev_yaw = rpy(2);

    sum_sq_all += ex_norm * ex_norm;
    ++count_all;
    if (t >= 17.0) {
      sum_sq_steady += ex_norm * ex_norm;
      ++count_steady;
    }
    m.max_pos_err = std::max(m.max_pos_err, ex_norm);
    m.max_ortho_err = std::max(m.max_ortho_err, ortho);
    m.max_omega3_deg = std::max(m.max_omega3_deg, std::abs(state.omega(2)) * 180.0 / M_PI);
    for (int i = 0; i < (fault_active ? 3 : 4); ++i) {
      m.max_thrust = std::max(m.max_thrust, alloc_res.thrusts(i));
      m.min_active_thrust = std::min(m.min_active_thrust, alloc_res.thrusts(i));
    }
    if (alloc_res.saturated) ++sat_count;
    m.final_pos_err = ex_norm;
    m.final_psi = psi_val;

    if (step % opt.log_stride == 0 || step == total_steps) {
      ofs << t << ','
          << state.x(0) << ',' << state.x(1) << ',' << state.x(2) << ','
          << ref.x(0) << ',' << ref.x(1) << ',' << ref.x(2) << ','
          << ex(0) << ',' << ex(1) << ',' << ex(2) << ','
          << psi_val << ','
          << state.omega(0) << ',' << state.omega(1) << ',' << state.omega(2) << ','
          << rpy(0) << ',' << rpy(1) << ',' << rpy(2) << ',' << yaw_unwrapped << ','
          << f_cmd << ',' << alloc_res.f_actual << ','
          << alloc_res.M_actual(0) << ',' << alloc_res.M_actual(1) << ',' << alloc_res.M_actual(2) << ','
          << alloc_res.thrusts(0) << ',' << alloc_res.thrusts(1) << ','
          << alloc_res.thrusts(2) << ',' << alloc_res.thrusts(3) << ','
          << (fault_active ? 1 : 0) << ',' << (ftc_active ? 1 : 0) << ','
          << ortho << '\n';
    }

    if (step < total_steps) {
      plant.step(state, alloc_res.thrusts, fault_active, Vec3::Zero(), opt.dt);
    }
  }

  m.rmse_pos_total = std::sqrt(sum_sq_all / std::max(1, count_all));
  m.rmse_pos_steady = std::sqrt(sum_sq_steady / std::max(1, count_steady));
  m.sat_ratio = static_cast<double>(sat_count) / std::max(1, count_all);
  return m;
}

RunMetrics runMonteCarlo(const std::string& mc_name,
                         DisturbanceType dist_type,
                         const QuadrotorParams& base_params,
                         const GeometricControlParams& ctrl_params,
                         const CliOptions& opt,
                         const fs::path& out_csv) {
  std::mt19937 rng(opt.seed + (dist_type == DisturbanceType::None ? 100 : 200));
  std::uniform_real_distribution<double> mass_dist(0.5 * base_params.mass, 1.5 * base_params.mass);

  const double duration_s = 15.0;
  const int total_steps = static_cast<int>(std::round(duration_s / opt.dt));
  const int ctrl_stride = std::max(1, static_cast<int>(std::round((1.0 / opt.ctrl_hz) / opt.dt)));

  fs::create_directories(out_csv.parent_path());
  std::ofstream ofs(out_csv);
  ofs << std::fixed << std::setprecision(6);
  ofs << "trial,mass,t,ex,ey,ez\n";

  RunMetrics agg;
  agg.name = mc_name;
  double sum_rmse_steady = 0.0;

  for (int trial = 0; trial < opt.mc_trials; ++trial) {
    QuadrotorParams trial_params = base_params;
    trial_params.mass = mass_dist(rng);

    // Match the paper's Fig. 8 / Fig. 19 Monte Carlo setup: vary UAV mass +/-50%
    // while keeping all controller gains (k_x, k_v, k_q, k_Omega, J_0) fixed.
    GeometricControlParams trial_ctrl = ctrl_params;
    trial_ctrl.nominal_mass = trial_params.mass;

    QuadrotorPlant plant(trial_params, opt.realism);
    GeometricFtcController ctrl(trial_ctrl);
    ControlAllocator alloc(trial_params);
    TrajectoryGenerator traj(LissajousShape::Figure8);

    SinusoidalDisturbanceParams sin_p;
    StochasticDisturbanceParams sto_p;
    sto_p.seed = opt.seed + static_cast<unsigned int>(trial);
    DisturbanceModel dist(dist_type, sin_p, sto_p);

    QuadrotorState state = makeInvertedInitialState();
    std::mt19937 noise_rng(opt.realism.noise_seed + static_cast<unsigned int>(trial));

    GeometricControlOutput ctrl_out;
    AllocationResult alloc_res;

    double sum_sq_steady = 0.0;
    int count_steady = 0;

    for (int step = 0; step <= total_steps; ++step) {
      const double t = step * opt.dt;
      const TrajectoryReference ref = traj.sample(t);

      if (step % ctrl_stride == 0) {
        const QuadrotorState meas = applyMeasurementNoise(state, opt.realism, noise_rng);
        ctrl_out = ctrl.compute(meas, ref);
        alloc_res = alloc.allocateThreeRotors(ctrl_out.f_cmd, ctrl_out.M_cmd(0), ctrl_out.M_cmd(1));
      }
      const Vec3 dist_force = (step == 0) ? dist.currentForce(t, state.v)
                                          : dist.step(t, opt.dt, state.v);

      const Vec3 ex = state.x - ref.x;
      const double ex_norm = ex.norm();
      if (t >= 5.0) {
        sum_sq_steady += ex_norm * ex_norm;
        ++count_steady;
      }
      agg.max_pos_err = std::max(agg.max_pos_err, ex_norm);
      agg.max_ortho_err = std::max(agg.max_ortho_err, orthogonalityError(state.R));

      if (step % opt.log_stride == 0 || step == total_steps) {
        ofs << trial << ',' << trial_params.mass << ',' << t << ','
            << ex(0) << ',' << ex(1) << ',' << ex(2) << '\n';
      }

      if (step < total_steps) {
        plant.stepDirectWrench(state, ctrl_out.f_proj, ctrl_out.M_cmd(0), ctrl_out.M_cmd(1),
                               alloc_res.thrusts, dist_force, opt.dt);
      }
    }
    sum_rmse_steady += std::sqrt(sum_sq_steady / std::max(1, count_steady));
  }

  agg.rmse_pos_steady = sum_rmse_steady / std::max(1, opt.mc_trials);
  return agg;
}

void writeMetricsJson(const std::vector<RunMetrics>& metrics, const fs::path& path) {
  fs::create_directories(path.parent_path());
  std::ofstream ofs(path);
  ofs << std::fixed << std::setprecision(6);
  ofs << "[\n";
  for (size_t i = 0; i < metrics.size(); ++i) {
    const auto& m = metrics[i];
    ofs << "  {\n"
        << "    \"name\": \"" << m.name << "\",\n"
        << "    \"rmse_pos_total\": " << m.rmse_pos_total << ",\n"
        << "    \"rmse_pos_steady\": " << m.rmse_pos_steady << ",\n"
        << "    \"max_pos_err\": " << m.max_pos_err << ",\n"
        << "    \"final_pos_err\": " << m.final_pos_err << ",\n"
        << "    \"final_psi\": " << m.final_psi << ",\n"
        << "    \"settling_time\": " << m.settling_time << ",\n"
        << "    \"max_ortho_err\": " << std::scientific << m.max_ortho_err << std::fixed << ",\n"
        << "    \"max_thrust\": " << m.max_thrust << ",\n"
        << "    \"min_active_thrust\": " << (m.min_active_thrust < 1e8 ? m.min_active_thrust : 0.0) << ",\n"
        << "    \"sat_ratio\": " << m.sat_ratio << ",\n"
        << "    \"max_omega3_deg\": " << m.max_omega3_deg << "\n"
        << "  }" << (i + 1 < metrics.size() ? "," : "") << "\n";
  }
  ofs << "]\n";
}

void printUsage() {
  std::cout << "Usage: simha2025_sim [options]\n"
            << "  --scenario <all|shapes|nominal|sinusoid|stochastic|hover|mc_nodist|mc_dist>\n"
            << "  --out-dir <dir>         Output directory for CSV/JSON (default: results)\n"
            << "  --dt <sec>              Plant RK4 timestep (default: 0.001)\n"
            << "  --ctrl-hz <Hz>          Controller update rate (default: 1000)\n"
            << "  --mc-trials <N>         Monte Carlo trials (default: 30)\n"
            << "  --seed <uint>           Random seed (default: 2025)\n"
            << "  --motor-tau <sec>       Optional 1st-order motor lag (default: 0)\n"
            << "  --fault-delay <sec>     Optional fault detection delay in hover (default: 0)\n"
            << "  --noise-pos <m>         Optional position sensor noise std (default: 0)\n"
            << "  --noise-vel <m/s>       Optional velocity sensor noise std (default: 0)\n"
            << "  --noise-omega <rad/s>   Optional gyro noise std (default: 0)\n";
}

CliOptions parseArgs(int argc, char** argv) {
  CliOptions opt;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto next = [&]() -> std::string {
      if (i + 1 >= argc) {
        throw std::runtime_error("Missing value for argument: " + a);
      }
      return argv[++i];
    };
    if (a == "-h" || a == "--help") {
      printUsage();
      std::exit(0);
    } else if (a == "--scenario") {
      opt.scenario = next();
    } else if (a == "--out-dir") {
      opt.out_dir = next();
    } else if (a == "--dt") {
      opt.dt = std::stod(next());
    } else if (a == "--ctrl-hz") {
      opt.ctrl_hz = std::stod(next());
    } else if (a == "--mc-trials") {
      opt.mc_trials = std::stoi(next());
    } else if (a == "--seed") {
      opt.seed = static_cast<unsigned int>(std::stoul(next()));
    } else if (a == "--motor-tau") {
      opt.realism.motor_tau = std::stod(next());
    } else if (a == "--fault-delay") {
      opt.realism.fault_delay = std::stod(next());
    } else if (a == "--noise-pos") {
      opt.realism.noise_pos = std::stod(next());
    } else if (a == "--noise-vel") {
      opt.realism.noise_vel = std::stod(next());
    } else if (a == "--noise-omega") {
      opt.realism.noise_omega = std::stod(next());
    } else {
      throw std::runtime_error("Unknown argument: " + a);
    }
  }
  return opt;
}

} // namespace

int main(int argc, char** argv) {
  try {
    const CliOptions opt = parseArgs(argc, argv);
    const fs::path out_root(opt.out_dir);
    fs::create_directories(out_root);

    QuadrotorParams plant_params;
    GeometricControlParams ctrl_params;
    std::vector<RunMetrics> all_metrics;

    const auto want = [&](const std::string& s) {
      return opt.scenario == "all" || opt.scenario == s;
    };

    if (want("shapes")) {
      std::cout << "[1/6] Running Fig. 3 Lissajous shape family (line, arc, circle, figure8)...\n";
      for (LissajousShape sh : {LissajousShape::Line, LissajousShape::Arc,
                                LissajousShape::Circle, LissajousShape::Figure8}) {
        TrajectoryGenerator tg(sh);
        auto m = runTrajectorySim("shape_" + tg.name(), sh, DisturbanceType::None,
                                  plant_params, ctrl_params, opt,
                                  out_root / ("shape_" + tg.name() + ".csv"),
                                  15.0, opt.seed, true);
        if (sh != LissajousShape::Figure8) {
          all_metrics.push_back(m);
        }
      }
    }

    if (want("nominal")) {
      std::cout << "[2/6] Running Figs. 4-7 nominal figure-8 inverted recovery...\n";
      auto m = runTrajectorySim("nominal_figure8", LissajousShape::Figure8, DisturbanceType::None,
                                plant_params, ctrl_params, opt,
                                out_root / "nominal_figure8.csv",
                                15.0, opt.seed, true);
      all_metrics.push_back(m);
      std::cout << "  steady RMSE=" << m.rmse_pos_steady << " m, final_psi=" << m.final_psi
                << ", max_ortho=" << m.max_ortho_err << "\n";
    }

    if (want("sinusoid")) {
      std::cout << "[3/6] Running Figs. 9a, 10-13 sinusoidal disturbance figure-8...\n";
      auto m = runTrajectorySim("sinusoid_figure8", LissajousShape::Figure8, DisturbanceType::Sinusoidal,
                                plant_params, ctrl_params, opt,
                                out_root / "sinusoid_figure8.csv",
                                15.0, opt.seed, true);
      all_metrics.push_back(m);
      std::cout << "  steady RMSE=" << m.rmse_pos_steady << " m, final_psi=" << m.final_psi << "\n";
    }

    if (want("stochastic")) {
      std::cout << "[4/6] Running Figs. 9b, 14-17 stochastic turbulence/gust figure-8...\n";
      auto m = runTrajectorySim("stochastic_figure8", LissajousShape::Figure8, DisturbanceType::Stochastic,
                                plant_params, ctrl_params, opt,
                                out_root / "stochastic_figure8.csv",
                                15.0, opt.seed, true);
      all_metrics.push_back(m);
      std::cout << "  steady RMSE=" << m.rmse_pos_steady << " m, final_psi=" << m.final_psi << "\n";
    }

    if (want("hover")) {
      std::cout << "[5/6] Running Fig. 18 hover scenario with sudden motor-4 failure at t=10 s...\n";
      auto m = runHoverFaultSim(plant_params, ctrl_params, opt, out_root / "hover_fault.csv");
      all_metrics.push_back(m);
      std::cout << "  post-fault steady RMSE=" << m.rmse_pos_steady
                << " m, max_omega3=" << m.max_omega3_deg << " deg/s\n";
    }

    if (want("mc_nodist")) {
      std::cout << "[6a/6] Running Fig. 8 Monte Carlo (" << opt.mc_trials
                << " trials, +/-50% mass, no disturbance)...\n";
      auto m = runMonteCarlo("mc_nodist", DisturbanceType::None, plant_params, ctrl_params,
                             opt, out_root / "mc_nodist.csv");
      all_metrics.push_back(m);
      std::cout << "  mean steady RMSE=" << m.rmse_pos_steady << " m\n";
    }

    if (want("mc_dist")) {
      std::cout << "[6b/6] Running Fig. 19 Monte Carlo (" << opt.mc_trials
                << " trials, +/-50% mass, sinusoidal disturbance)...\n";
      auto m = runMonteCarlo("mc_dist", DisturbanceType::Sinusoidal, plant_params, ctrl_params,
                             opt, out_root / "mc_dist.csv");
      all_metrics.push_back(m);
      std::cout << "  mean steady RMSE=" << m.rmse_pos_steady << " m\n";
    }

    writeMetricsJson(all_metrics, out_root / "metrics_summary.json");
    std::cout << "Done. Outputs saved to " << out_root.string() << "\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
}
