#pragma once

#include "simha2025/types.hpp"
#include <random>

namespace simha2025 {

enum class DisturbanceType {
  None,
  Sinusoidal, // Eq. (65): d(t) = [A1, A2, A3]^T * sin(2*pi*t), A = [0, 3, 1] N (Fig. 9a)
  Stochastic  // Section "Disturbance models": f_OU + f_LF + f_gust + f_drag (Fig. 9b)
};

struct SinusoidalDisturbanceParams {
  Vec3 amplitude = Vec3(0.0, 3.0, 1.0); // [N] matching Fig. 9a
  double freq_hz = 1.0;                 // sin(2*pi*f*t)
};

struct StochasticDisturbanceParams {
  // Exact parameters from Simha & Ambroziak (2025), "Disturbance models"
  Vec3 tau_ou = Vec3(0.18, 0.18, 0.24);
  Vec3 sigma_ou = Vec3(0.55, 0.55, 0.80);

  Vec3 tau_lf = Vec3(7.0, 7.0, 9.0);
  Vec3 sigma_lf = Vec3(0.24, 0.24, 0.35);

  Vec3 tau_gust = Vec3(0.30, 0.30, 0.45);
  double lambda_gust = 0.45; // Poisson arrival rate [1/s]
  Vec3 gust_rms = Vec3(0.75, 0.75, 1.05);

  Vec3 drag_C = Vec3(0.10, 0.10, 0.20); // f_drag = -C * v [N*s/m]
  unsigned int seed = 2025;
};

class DisturbanceModel {
 public:
  explicit DisturbanceModel(DisturbanceType type,
                            SinusoidalDisturbanceParams sin_p = {},
                            StochasticDisturbanceParams sto_p = {});

  void reset(unsigned int seed_override = 0);

  // Advance internal stochastic states by dt and return total translational disturbance [N]
  Vec3 step(double t, double dt, const Vec3& v);

  // Return current disturbance force without advancing stochastic state (for RK4 substeps)
  Vec3 currentForce(double t, const Vec3& v) const;

  DisturbanceType type() const { return type_; }

 private:
  DisturbanceType type_;
  SinusoidalDisturbanceParams sin_p_;
  StochasticDisturbanceParams sto_p_;
  std::mt19937 rng_;
  Vec3 f_ou_ = Vec3::Zero();
  Vec3 f_lf_ = Vec3::Zero();
  Vec3 f_gust_ = Vec3::Zero();
};

} // namespace simha2025
