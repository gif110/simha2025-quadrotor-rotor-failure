#include "simha2025/trajectory.hpp"
#include <cmath>

namespace simha2025 {

TrajectoryGenerator::TrajectoryGenerator(LissajousShape shape) : shape_(shape) {
  switch (shape_) {
    case LissajousShape::Line:
      // Fig. 3 top-left: diagonal straight line segment in XY at z = 6 m
      Ax_ = 2.0; Ay_ = 2.0;
      wx_ = 1.0; wy_ = 1.0;
      px_ = -0.5 * M_PI; py_ = -0.5 * M_PI;
      z0_ = 6.0;
      break;
    case LissajousShape::Arc:
      // Fig. 3 top-right: parabolic arc in XY at z = 6 m
      Ax_ = 2.0; Ay_ = 2.0;
      wx_ = 1.0; wy_ = 2.0;
      px_ = 0.0; py_ = 0.5 * M_PI;
      z0_ = 6.0;
      break;
    case LissajousShape::Circle:
      // Fig. 3 bottom-left: circle of radius 2 m at z = 6 m
      Ax_ = 2.0; Ay_ = 2.0;
      wx_ = 1.0; wy_ = 1.0;
      px_ = -0.5 * M_PI; py_ = 0.0;
      z0_ = 6.0;
      break;
    case LissajousShape::Figure8:
      // Fig. 3 bottom-right & Fig. 4b:
      //   x_d(t) = -2 cos(t) = 2 sin(t - pi/2)
      //   y_d(t) =  2 sin(2t)
      //   z_d(t) =  6
      Ax_ = 2.0; Ay_ = 2.0;
      wx_ = 1.0; wy_ = 2.0;
      px_ = -0.5 * M_PI; py_ = 0.0;
      z0_ = 6.0;
      break;
    case LissajousShape::Hover:
      // Fig. 18: hover at z_d = 2.0 m
      Ax_ = 0.0; Ay_ = 0.0;
      wx_ = 0.0; wy_ = 0.0;
      px_ = 0.0; py_ = 0.0;
      z0_ = 2.0;
      break;
  }
}

TrajectoryReference TrajectoryGenerator::sample(double t) const {
  TrajectoryReference ref;
  if (shape_ == LissajousShape::Hover) {
    // Smooth minimum-jerk takeoff over [0, 3.0 s] from z = 0 to z = 2.0 m (matching Fig. 18c)
    const double T_rise = 3.0;
    if (t < T_rise) {
      const double tau = t / T_rise;
      const double tau2 = tau * tau;
      const double tau3 = tau2 * tau;
      const double tau4 = tau3 * tau;
      const double tau5 = tau4 * tau;
      ref.x(2) = z0_ * (10.0 * tau3 - 15.0 * tau4 + 6.0 * tau5);
      ref.v(2) = z0_ * (30.0 * tau2 - 60.0 * tau3 + 30.0 * tau4) / T_rise;
      ref.a(2) = z0_ * (60.0 * tau - 180.0 * tau2 + 120.0 * tau3) / (T_rise * T_rise);
      ref.j(2) = z0_ * (60.0 - 360.0 * tau + 360.0 * tau2) / (T_rise * T_rise * T_rise);
      ref.s(2) = z0_ * (-360.0 + 720.0 * tau) / (T_rise * T_rise * T_rise * T_rise);
    } else {
      ref.x(2) = z0_;
    }
    return ref;
  }

  const double tx = wx_ * t + px_;
  const double ty = wy_ * t + py_;
  const double sx = std::sin(tx), cx = std::cos(tx);
  const double sy = std::sin(ty), cy = std::cos(ty);

  const double wx2 = wx_ * wx_, wx3 = wx2 * wx_, wx4 = wx3 * wx_;
  const double wy2 = wy_ * wy_, wy3 = wy2 * wy_, wy4 = wy3 * wy_;

  ref.x = Vec3(Ax_ * sx,          Ay_ * sy,          z0_);
  ref.v = Vec3(Ax_ * wx_ * cx,    Ay_ * wy_ * cy,    0.0);
  ref.a = Vec3(-Ax_ * wx2 * sx,  -Ay_ * wy2 * sy,    0.0);
  ref.j = Vec3(-Ax_ * wx3 * cx,  -Ay_ * wy3 * cy,    0.0);
  ref.s = Vec3(Ax_ * wx4 * sx,    Ay_ * wy4 * sy,    0.0);
  return ref;
}

std::string TrajectoryGenerator::name() const {
  switch (shape_) {
    case LissajousShape::Line:    return "line";
    case LissajousShape::Arc:     return "arc";
    case LissajousShape::Circle:  return "circle";
    case LissajousShape::Figure8: return "figure8";
    case LissajousShape::Hover:   return "hover";
  }
  return "unknown";
}

} // namespace simha2025
