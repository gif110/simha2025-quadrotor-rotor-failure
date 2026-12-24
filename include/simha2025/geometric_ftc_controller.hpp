#pragma once

#include "simha2025/types.hpp"

namespace simha2025 {

// Smooth C^2 linear saturation function sigma(s; a, b) per Definition 3.2.1:
//   sigma(s) = s                      for |s| <= a
//   sigma(s) = sign(s)*(a + L*tanh((|s|-a)/L)), L = b - a  for |s| > a
struct SmoothSaturation {
  double a = 1.0;
  double b = 2.0;

  double eval(double s) const;
  double deriv1(double s) const;
  double deriv2(double s) const;
};

// Standalone two-stage geometric fault-tolerant controller (Algorithm 1, Eqs. 10-43).
// Zero simulation or IO dependencies for straightforward embedded/ROS deployment.
class GeometricFtcController {
 public:
  explicit GeometricFtcController(const GeometricControlParams& params);

  // Compute total thrust f and reduced attitude control torques M = [M1, M2, 0]^T
  GeometricControlOutput compute(const QuadrotorState& state,
                                 const TrajectoryReference& ref) const;

  // Static helpers exposed for mathematical verification and unit testing
  static double reducedAttitudePsi(const Vec3& q, const Vec3& q_d);
  static Vec3 reducedAttitudeError(const Vec3& q, const Vec3& q_d);
  static Vec3 transportMap(const Vec3& q, const Vec3& q_d, const Vec3& q_d_dot);

  const GeometricControlParams& params() const { return params_; }

 private:
  GeometricControlParams params_;
  SmoothSaturation sigma1_;
  SmoothSaturation sigma2_;
};

} // namespace simha2025
