#pragma once

#include "simha2025/types.hpp"

namespace simha2025 {

// Skew-symmetric matrix hat: R^3 -> so(3) such that hat(a) * b = a x b
Mat3 hat(const Vec3& w);

// Inverse map vee: so(3) -> R^3
Vec3 vee(const Mat3& W);

// Rodrigues exponential map exp: so(3) -> SO(3), R = exp(hat(phi))
Mat3 expSO3(const Vec3& phi);

// Rotation about body/inertial X axis by angle [rad]
Mat3 rotX(double rad);

// Project matrix to nearest valid SO(3) rotation matrix via SVD (guarding long runs)
Mat3 projectSO3(const Mat3& M);

// Extract ZYX Euler angles [roll, pitch, yaw] in radians from R = Rz(yaw)*Ry(pitch)*Rx(roll)
Vec3 rotationToRPY(const Mat3& R);

// Frobenius orthogonality error ||R^T R - I||_F
double orthogonalityError(const Mat3& R);

} // namespace simha2025
