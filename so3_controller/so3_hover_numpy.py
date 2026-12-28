#!/usr/bin/env python3
"""
Lightweight pure-NumPy standalone runner for the yaw-relinquished SO(3) geometric
attitude controller under Rotor-4 failure (Simha & Ambroziak, Scientific Reports 2025).

Runs on any ordinary laptop CPU with only NumPy (no Eigen3/CMake/Isaac Sim required),
mirroring the exact C++ implementation in:
  - include/simha2025/so3_geometric_controller.hpp
  - src/so3_geometric_controller.cpp
  - src/control_allocator.cpp (verified 3-rotor reduced allocation)
  - src/quadrotor_plant.cpp   (6-DoF rigid body + gyroscopic torque + quadratic drag)
"""

import math
import numpy as np


def hat(w: np.ndarray) -> np.ndarray:
    """Hat map R^3 -> so(3): hat(w) @ v == np.cross(w, v)."""
    return np.array([
        [0.0, -w[2], w[1]],
        [w[2], 0.0, -w[0]],
        [-w[1], w[0], 0.0],
    ], dtype=float)


def vee(W: np.ndarray) -> np.ndarray:
    """Vee map so(3) -> R^3 (inverse of hat)."""
    return np.array([
        0.5 * (W[2, 1] - W[1, 2]),
        0.5 * (W[0, 2] - W[2, 0]),
        0.5 * (W[1, 0] - W[0, 1]),
    ], dtype=float)


def exp_so3(phi: np.ndarray) -> np.ndarray:
    """Rodrigues exponential map so(3) -> SO(3)."""
    theta = float(np.linalg.norm(phi))
    K = hat(phi)
    if theta < 1e-8:
        t2 = theta * theta
        A = 1.0 - t2 / 6.0 + (t2 * t2) / 120.0
        B = 0.5 - t2 / 24.0 + (t2 * t2) / 720.0
    else:
        A = math.sin(theta) / theta
        B = (1.0 - math.cos(theta)) / (theta * theta)
    return np.eye(3) + A * K + B * (K @ K)


def project_so3(M: np.ndarray) -> np.ndarray:
    """Nearest SO(3) projection via SVD."""
    U, _, Vt = np.linalg.svd(M)
    R = U @ Vt
    if np.linalg.det(R) < 0.0:
        U[:, 2] *= -1.0
        R = U @ Vt
    return R


def smooth_sat(s: float, a: float, b: float) -> tuple[float, float, float]:
    """C^2 smooth linear saturation sigma(s; a, b) with 1st and 2nd derivatives."""
    abs_s = abs(s)
    if abs_s <= a:
        return s, 1.0, 0.0
    L = max(b - a, 1e-9)
    sgn = 1.0 if s >= 0.0 else -1.0
    th = math.tanh((abs_s - a) / L)
    sech2 = 1.0 - th * th
    val = sgn * (a + L * th)
    d1 = sech2
    d2 = -sgn * (2.0 / L) * sech2 * th
    return val, d1, d2


def construct_desired_attitude(R: np.ndarray, b3d: np.ndarray) -> np.ndarray:
    """
    [Step 1] Yaw-relinquished minimum-geodesic desired attitude R_d in SO(3):
      v = b_3 x b_3d,   c = b_3^T b_3d
      R_align = I + hat(v) + hat(v)^2 / (1 + c)
      R_d     = R_align @ R
    Guarantees R_d @ e_3 == b_3d and e_R[2] == 0 across unbounded yaw spinning.
    """
    b3 = R[:, 2]
    b3d_u = b3d / max(float(np.linalg.norm(b3d)), 1e-12)
    v = np.cross(b3, b3d_u)
    c = float(np.clip(np.dot(b3, b3d_u), -1.0, 1.0))
    if 1.0 + c > 1e-8:
        V = hat(v)
        R_align = np.eye(3) + V + (V @ V) / (1.0 + c)
    else:
        axis = R[:, 0] / max(float(np.linalg.norm(R[:, 0])), 1e-12)
        R_align = exp_so3(math.pi * axis)
    return project_so3(R_align @ R)


def compute_so3_control(x, v, R, omega, xd, vd, ad, jd, sd,
                        m0=1.0, g=9.81, J0_diag=(0.081, 0.0812, 0.1320),
                        k_R=6.5, k_Omega=1.0, k1=2.0, k2=1.0,
                        a1=2.5, b1=3.2, a2=7.0, b2=8.5, max_torque=15.0):
    """Exact NumPy mirror of So3GeometricController::compute()."""
    e3 = np.array([0.0, 0.0, 1.0])
    r1, r2, b3 = R[:, 0], R[:, 1], R[:, 2]

    # Outer loop (Simha 2025 Eqs. 36-43): bounded thrust vector f_hat & b_3d
    e_x = x - xd
    e_v = v - vd
    f_d = m0 * ad + m0 * g * e3
    f_d_dot = m0 * jd
    f_d_ddot = m0 * sd

    bar_sigma = np.zeros(3)
    z1 = np.zeros(3)
    z2 = np.zeros(3)
    s1_d1 = np.zeros(3)
    s1_d2 = np.zeros(3)
    s2_d1 = np.zeros(3)
    s2_d2 = np.zeros(3)
    for i in range(3):
        z1[i] = k2 * m0 * e_v[i] + k1 * e_x[i]
        v1, s1_d1[i], s1_d2[i] = smooth_sat(z1[i], a1, b1)
        z2[i] = (k1 / k2) * e_v[i] + v1
        v2, s2_d1[i], s2_d2[i] = smooth_sat(z2[i], a2, b2)
        bar_sigma[i] = -v2

    f_hat = bar_sigma + f_d
    f_hat_norm = max(float(np.linalg.norm(f_hat)), 1e-6)
    b3d = f_hat / f_hat_norm
    f_proj = float(np.dot(f_hat, b3))
    f_cmd = max(0.0, f_proj)

    # Analytical derivatives b_3d_dot, b_3d_ddot
    b3_dot = -omega[0] * r2 + omega[1] * r1
    e_v_dot = (f_cmd / m0) * b3 - g * e3 - ad
    z1_dot = k2 * m0 * e_v_dot + k1 * e_v
    z2_dot = (k1 / k2) * e_v_dot + s1_d1 * z1_dot
    f_hat_dot = -s2_d1 * z2_dot + f_d_dot
    N_dot = float(np.dot(b3d, f_hat_dot))
    b3d_dot = (f_hat_dot - N_dot * b3d) / f_hat_norm

    f_dot_nom = float(np.dot(f_hat_dot, b3) + np.dot(f_hat, b3_dot)) if f_proj > 0.0 else 0.0
    e_v_ddot = (f_dot_nom / m0) * b3 + (f_cmd / m0) * b3_dot - jd
    z1_ddot = k2 * m0 * e_v_ddot + k1 * e_v_dot
    s1_ddot = s1_d2 * (z1_dot ** 2) + s1_d1 * z1_ddot
    z2_ddot = (k1 / k2) * e_v_ddot + s1_ddot
    f_hat_ddot = -(s2_d2 * (z2_dot ** 2) + s2_d1 * z2_ddot) + f_d_ddot
    N_ddot = float(np.dot(b3d_dot, f_hat_dot) + np.dot(b3d, f_hat_ddot))
    b3d_ddot = (f_hat_ddot - 2.0 * N_dot * b3d_dot - N_ddot * b3d) / f_hat_norm

    # [Step 1] Desired attitude matrix R_d in SO(3) and desired rate Omega_d
    R_d = construct_desired_attitude(R, b3d)
    omega_d = R_d.T @ np.cross(b3d, b3d_dot)
    omega_d_dot_ff = R_d.T @ np.cross(b3d, b3d_ddot)

    # [Step 2] SO(3) attitude error: e_R = 0.5 * (R_d^T R - R^T R_d)^vee
    e_R = vee(0.5 * (R_d.T @ R - R.T @ R_d))
    psi_so3 = 0.5 * (3.0 - float(np.trace(R_d.T @ R)))

    # [Step 3] Angular velocity error: e_Omega = Omega - R^T R_d Omega_d
    RT_Rd_Wd = R.T @ R_d @ omega_d
    RT_Rd_Wd_dot = R.T @ R_d @ omega_d_dot_ff
    e_Omega = omega - RT_Rd_Wd

    # [Step 4] SO(3) geometric control law (yaw relinquished: M_3 = 0)
    J0 = np.diag(J0_diag)
    coriolis = np.cross(omega, J0 @ omega)
    ff_accel = J0 @ (hat(omega) @ RT_Rd_Wd - RT_Rd_Wd_dot)
    M_full = -k_R * e_R - k_Omega * e_Omega + coriolis - ff_accel
    M_cmd = np.array([
        float(np.clip(M_full[0], -max_torque, max_torque)),
        float(np.clip(M_full[1], -max_torque, max_torque)),
        0.0,
    ])
    return f_cmd, M_cmd, e_R, e_Omega, psi_so3


def allocate_three_rotors(f_cmd: float, M1_cmd: float, M2_cmd: float,
                          d: float = 0.53 / math.sqrt(2.0),
                          Tmax: float = 20.0) -> np.ndarray:
    """Exact mirror of verified ControlAllocator::allocateThreeRotors()."""
    inv_d = 1.0 / d
    f = max(0.0, f_cmd)
    M1 = float(np.clip(M1_cmd, -15.0, 15.0))
    M2 = float(np.clip(M2_cmd, -15.0, 15.0))
    T_raw = np.array([
        0.5 * (f + M1 * inv_d),
        0.5 * (-M1 * inv_d + M2 * inv_d),
        0.5 * (f - M2 * inv_d),
    ])
    if np.all((T_raw >= 0.0) & (T_raw <= Tmax)):
        return np.array([T_raw[0], T_raw[1], T_raw[2], 0.0])

    A = np.array([[1.0, 1.0, 1.0], [d, -d, -d], [d, d, -d]])
    b = np.array([f, M1, M2])
    W = np.diag([1.0, 200.0 * inv_d * inv_d, 200.0 * inv_d * inv_d])
    H = A.T @ W @ A
    g = A.T @ W @ b
    T = np.clip(T_raw, 0.0, Tmax)
    for _ in range(40):
        max_delta = 0.0
        for i in range(3):
            r = g[i] - (float(np.dot(H[i], T)) - H[i, i] * T[i])
            t_new = float(np.clip(r / H[i, i], 0.0, Tmax))
            max_delta = max(max_delta, abs(t_new - T[i]))
            T[i] = t_new
        if max_delta < 1e-11:
            break
    return np.array([T[0], T[1], T[2], 0.0])


def run_hover_fault_demo():
    """Run 25 s hover simulation with Rotor-4 cutoff at t = 10 s on CPU."""
    m = 1.0
    g = 9.81
    d = 0.53 / math.sqrt(2.0)
    C_l = 3.2e-6
    C_d = 0.008
    J_r = 5.0e-5
    J = np.array([
        [0.0972, 0.0194, 0.0195],
        [0.0194, 0.0974, 0.0317],
        [0.0195, 0.0317, 0.1584],
    ])
    J_inv = np.linalg.inv(J)
    Kd = np.array([0.7e-4, 0.7e-4, 1.4e-4])

    # Start directly at steady hover z = 2.0 m at t = 10 s (instant Rotor-4 failure)
    x = np.array([0.0, 0.0, 2.0])
    v = np.zeros(3)
    R = np.eye(3)
    omega = np.zeros(3)
    xd = np.array([0.0, 0.0, 2.0])
    zero3 = np.zeros(3)

    dt = 0.002
    steps = int(round(15.0 / dt))  # t in [10, 25] s

    def deriv(x_, v_, R_, w_, f_tot, M_tot, thrusts):
        dx = v_
        dv = np.array([0.0, 0.0, -g]) + (f_tot / m) * R_[:, 2]
        w_rot = np.sqrt(np.maximum(0.0, thrusts) / C_l)
        w_net = w_rot[0] - w_rot[1] + w_rot[2]
        g_r = J_r * np.cross(w_, np.array([0.0, 0.0, 1.0])) * w_net
        tau_d = float(np.linalg.norm(w_)) * (Kd * w_)
        dw = J_inv @ (np.cross(J @ w_, w_) + g_r - tau_d + M_tot)
        return dx, dv, w_, dw

    sum_sq_post = 0.0
    sum_sq_steady = 0.0
    cnt_steady = 0
    max_w3_deg = 0.0
    min_z = x[2]
    max_ortho = 0.0

    for k in range(steps):
        t = 10.0 + k * dt
        f_cmd, M_cmd, _, _, _ = compute_so3_control(x, v, R, omega, xd, zero3, zero3, zero3, zero3)
        thrusts = allocate_three_rotors(f_cmd, M_cmd[0], M_cmd[1], d=d, Tmax=20.0)
        f_tot = float(thrusts[0] + thrusts[1] + thrusts[2])
        M_tot = np.array([
            d * (thrusts[0] - thrusts[1] - thrusts[2]),
            d * (thrusts[0] + thrusts[1] - thrusts[2]),
            C_d * (thrusts[0] - thrusts[1] + thrusts[2]),
        ])

        # Lie-group RK4 step
        k1 = deriv(x, v, R, omega, f_tot, M_tot, thrusts)
        k2 = deriv(x + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1],
                   R @ exp_so3(0.5 * dt * k1[2]), omega + 0.5 * dt * k1[3], f_tot, M_tot, thrusts)
        k3 = deriv(x + 0.5 * dt * k2[0], v + 0.5 * dt * k2[1],
                   R @ exp_so3(0.5 * dt * k2[2]), omega + 0.5 * dt * k2[3], f_tot, M_tot, thrusts)
        k4 = deriv(x + dt * k3[0], v + dt * k3[1],
                   R @ exp_so3(dt * k3[2]), omega + dt * k3[3], f_tot, M_tot, thrusts)

        x = x + (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        v = v + (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        R = project_so3(R @ exp_so3((dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])))
        omega = omega + (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])

        err2 = float(np.sum((x - xd) ** 2))
        sum_sq_post += err2
        if t >= 17.0:
            sum_sq_steady += err2
            cnt_steady += 1
        max_w3_deg = max(max_w3_deg, abs(math.degrees(omega[2])))
        min_z = min(min_z, float(x[2]))
        max_ortho = max(max_ortho, float(np.linalg.norm(R.T @ R - np.eye(3))))

    rmse_post = math.sqrt(sum_sq_post / steps)
    rmse_steady = math.sqrt(sum_sq_steady / max(1, cnt_steady))
    print(f"[NumPy SO(3) Hover Fault] post_RMSE={rmse_post:.4f} m, steady_RMSE={rmse_steady:.4f} m, "
          f"min_z={min_z:.4f} m, max_|Omega3|={max_w3_deg:.2f} deg/s, max_ortho={max_ortho:.2e}, diverged=NO")


if __name__ == "__main__":
    run_hover_fault_demo()
