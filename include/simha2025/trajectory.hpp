#pragma once

#include "simha2025/types.hpp"
#include <string>

namespace simha2025 {

enum class LissajousShape {
  Line,    // Fig. 3 top-left
  Arc,     // Fig. 3 top-right
  Circle,  // Fig. 3 bottom-left
  Figure8, // Fig. 3 bottom-right & Figs. 4-17, 19
  Hover    // Fig. 18 (z_d = 2.0 m)
};

// Lissajous reference generator:
//   x_d(t) = Ax * sin(wx * t + px)
//   y_d(t) = Ay * sin(wy * t + py)
//   z_d(t) = z0
// Analytic up to 4th derivative (snap) for exact q_d, q_d_dot, q_d_ddot.
class TrajectoryGenerator {
 public:
  explicit TrajectoryGenerator(LissajousShape shape);

  TrajectoryReference sample(double t) const;
  std::string name() const;

 private:
  LissajousShape shape_;
  double Ax_ = 0.0, Ay_ = 0.0;
  double wx_ = 0.0, wy_ = 0.0;
  double px_ = 0.0, py_ = 0.0;
  double z0_ = 6.0;
};

} // namespace simha2025
