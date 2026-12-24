#include "simha2025/disturbances.hpp"
#include <cmath>

namespace simha2025 {

DisturbanceModel::DisturbanceModel(DisturbanceType type,
                                   SinusoidalDisturbanceParams sin_p,
                                   StochasticDisturbanceParams sto_p)
    : type_(type), sin_p_(sin_p), sto_p_(sto_p), rng_(sto_p.seed) {}

void DisturbanceModel::reset(unsigned int seed_override) {
  rng_.seed(seed_override != 0 ? seed_override : sto_p_.seed);
  f_ou_.setZero();
  f_lf_.setZero();
  f_gust_.setZero();
}

Vec3 DisturbanceModel::step(double t, double dt, const Vec3& v) {
  if (type_ == DisturbanceType::Stochastic) {
    std::normal_distribution<double> normal(0.0, 1.0);
    std::uniform_real_distribution<double> unif(0.0, 1.0);

    // Exact discrete Ornstein-Uhlenbeck updates for high-freq and low-freq components
    for (int i = 0; i < 3; ++i) {
      const double phi_ou = std::exp(-dt / sto_p_.tau_ou(i));
      f_ou_(i) = phi_ou * f_ou_(i) +
                 sto_p_.sigma_ou(i) * std::sqrt(std::max(0.0, 1.0 - phi_ou * phi_ou)) * normal(rng_);

      const double phi_lf = std::exp(-dt / sto_p_.tau_lf(i));
      f_lf_(i) = phi_lf * f_lf_(i) +
                 sto_p_.sigma_lf(i) * std::sqrt(std::max(0.0, 1.0 - phi_lf * phi_lf)) * normal(rng_);

      // Poisson shot-noise gusts with exponential decay
      f_gust_(i) *= std::exp(-dt / sto_p_.tau_gust(i));
    }

    const double p_jump = 1.0 - std::exp(-sto_p_.lambda_gust * dt);
    if (unif(rng_) < p_jump) {
      for (int i = 0; i < 3; ++i) {
        f_gust_(i) += sto_p_.gust_rms(i) * normal(rng_);
      }
    }
  }
  return currentForce(t, v);
}

Vec3 DisturbanceModel::currentForce(double t, const Vec3& v) const {
  if (type_ == DisturbanceType::None) {
    return Vec3::Zero();
  }
  if (type_ == DisturbanceType::Sinusoidal) {
    const double s = std::sin(2.0 * M_PI * sin_p_.freq_hz * t);
    return sin_p_.amplitude * s;
  }
  // Stochastic: f_OU + f_LF + f_gust - C * v
  const Vec3 f_drag = -sto_p_.drag_C.cwiseProduct(v);
  return f_ou_ + f_lf_ + f_gust_ + f_drag;
}

} // namespace simha2025
