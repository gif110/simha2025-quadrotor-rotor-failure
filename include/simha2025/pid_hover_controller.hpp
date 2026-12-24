#pragma once

#include "simha2025/types.hpp"

namespace simha2025 {

struct PidHoverParams {
  double kp_xy = 2.5;
  double kd_xy = 2.8;
  double kp_z = 6.0;
  double ki_z = 1.5;
  double kd_z = 4.2;
  double kp_att = 18.0;
  double kd_att = 6.5;
  double kp_yaw = 4.0;
  double kd_yaw = 2.0;
  double max_tilt_rad = 0.45;
  double nominal_mass = 1.0;
  double g = 9.81;
  Vec3 J0_diag = Vec3(0.081, 0.0812, 0.1320);
};

// Baseline 4-rotor cascaded PID controller used before sudden motor failure (t < 10 s)
class PidHoverController {
 public:
  explicit PidHoverController(const PidHoverParams& params = PidHoverParams{});

  void reset();
  void compute(const QuadrotorState& state, const TrajectoryReference& ref,
               double dt, double& f_cmd, Vec3& M_cmd);

 private:
  PidHoverParams params_;
  double int_z_ = 0.0;
};

} // namespace simha2025
