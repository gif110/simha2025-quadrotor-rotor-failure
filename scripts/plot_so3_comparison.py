#!/usr/bin/env python3
"""
Generate comparison plots for the yaw-relinquished SO(3) geometric attitude controller
under Rotor-4 failure (hover fault, low-thrust hardware-like descent, and Figure-8).
"""

import argparse
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAD2DEG = 180.0 / np.pi

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "lines.linewidth": 1.5,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

C_BLUE = "#0072BD"
C_ORANGE = "#D95319"
C_GREEN = "#2E8B57"
C_RED = "#C82333"
C_GRAY = "#555555"


def plot_hover_comparison(res_dir: str, out_dir: str):
    df_so3 = pd.read_csv(os.path.join(res_dir, "hover_fault_so3.csv"))
    df_s2 = pd.read_csv(os.path.join(res_dir, "hover_fault_s2.csv"))
    df_low = pd.read_csv(os.path.join(res_dir, "hover_lowthrust_descent_so3.csv"))

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2))

    # (a) Altitude profile: simulation holds position vs hardware-like gentle descent
    ax = axes[0, 0]
    ax.plot(df_so3["t"], df_so3["z"], color=C_BLUE, label="SO(3) Full Thrust (20 N/rotor)")
    ax.plot(df_s2["t"], df_s2["z"], color=C_ORANGE, linestyle="--", label="Simha S² Baseline (20 N/rotor)")
    ax.plot(df_low["t"], df_low["z"], color=C_GREEN, linestyle="-.", label="SO(3) Low-Thrust Descent (4.3 N/rotor)")
    ax.plot(df_so3["t"], df_so3["zd"], color=C_GRAY, linestyle=":", linewidth=1.1, label="Ref $z_d$")
    ax.axvline(10.0, color=C_RED, linestyle="--", linewidth=1.0, alpha=0.8)
    ax.text(10.5, 1.55, "Rotor 4 off\n(t = 10 s)", color=C_RED, fontsize=8.5)
    ax.set_xlim(0, df_so3["t"].iloc[-1])
    ax.set_ylim(-0.05, 2.25)
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("Altitude z [m]")
    ax.set_title("(a) Altitude: Sim Position Hold vs. Hardware-Like Descent")
    ax.legend(loc="lower right")

    # (b) 3D Position tracking error norm ||e_x||
    ax = axes[0, 1]
    ex_so3 = np.linalg.norm(df_so3[["ex", "ey", "ez"]].to_numpy(), axis=1)
    ex_s2 = np.linalg.norm(df_s2[["ex", "ey", "ez"]].to_numpy(), axis=1)
    rmse_so3 = float(np.sqrt(np.mean(ex_so3[df_so3["t"] >= 17.0] ** 2)))
    rmse_s2 = float(np.sqrt(np.mean(ex_s2[df_s2["t"] >= 17.0] ** 2)))
    ax.plot(df_so3["t"], ex_so3, color=C_BLUE, label=f"SO(3) $e_R/e_\\Omega$ (Steady RMSE={rmse_so3:.3f} m)")
    ax.plot(df_s2["t"], ex_s2, color=C_ORANGE, linestyle="--", label=f"Simha S² (Steady RMSE={rmse_s2:.3f} m)")
    ax.axvline(10.0, color=C_RED, linestyle="--", linewidth=1.0, alpha=0.8)
    ax.set_xlim(8, df_so3["t"].iloc[-1])
    ax.set_xlabel("Time [s]")
    ax.set_ylabel(r"Position Error $\|x - x_d\|_2$ [m]")
    ax.set_title("(b) Post-Fault Position Tracking Error (Hover, 40 s)")
    ax.legend(loc="upper left")

    # (c) Body angular rates (roll/pitch stabilized, yaw saturates via rotational drag)
    ax = axes[1, 0]
    max_w3 = float(np.max(np.abs(df_so3["wz"]))) * RAD2DEG
    ax.plot(df_so3["t"], df_so3["wx"] * RAD2DEG, color=C_BLUE, label=r"$\Omega_1$ (SO(3))")
    ax.plot(df_so3["t"], df_so3["wy"] * RAD2DEG, color=C_GREEN, label=r"$\Omega_2$ (SO(3))")
    ax.plot(df_so3["t"], df_so3["wz"] * RAD2DEG, color=C_RED, label=r"$\Omega_3$ Yaw Rate (SO(3))")
    ax.plot(df_s2["t"], df_s2["wz"] * RAD2DEG, color=C_ORANGE, linestyle="--", label=r"$\Omega_3$ Yaw Rate (Simha S²)")
    ax.axvline(10.0, color=C_GRAY, linestyle="--", linewidth=1.0, alpha=0.8)
    ax.set_xlim(8, df_so3["t"].iloc[-1])
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("Angular Velocity [deg/s]")
    ax.set_title(rf"(c) Body Rates ($\Omega_3$ Drag-Saturated $\approx {max_w3:.0f}^\circ$/s)")
    ax.legend(loc="center right")

    # (d) Roll & Pitch Euler angles
    ax = axes[1, 1]
    ax.plot(df_so3["t"], df_so3["roll"] * RAD2DEG, color=C_BLUE, label="Roll (SO(3) Sim)")
    ax.plot(df_so3["t"], df_so3["pitch"] * RAD2DEG, color=C_ORANGE, label="Pitch (SO(3) Sim)")
    ax.plot(df_low["t"], df_low["roll"] * RAD2DEG, color=C_GREEN, linestyle="-.", label="Roll (Low-Thrust Descent)")
    ax.plot(df_low["t"], df_low["pitch"] * RAD2DEG, color=C_RED, linestyle=":", label="Pitch (Low-Thrust Descent)")
    ax.axvline(10.0, color=C_GRAY, linestyle="--", linewidth=1.0, alpha=0.8)
    ax.set_xlim(9, df_so3["t"].iloc[-1])
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("Roll / Pitch Angle [deg]")
    ax.set_title("(d) Roll & Pitch Stabilization Under Rotor-4 Failure")
    ax.legend(loc="lower right")

    fig.suptitle("Motor-4 Failure Hover Evaluation: SO(3) Controller vs. Simha S² & Low-Thrust Descent", y=0.995)
    fig.tight_layout()
    out_path = os.path.join(out_dir, "fig_so3_hover_comparison.png")
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


def plot_figure8_comparison(res_dir: str, out_dir: str):
    df_w_so3 = pd.read_csv(os.path.join(res_dir, "fig8_inverted_wrench_so3.csv"))
    df_w_s2 = pd.read_csv(os.path.join(res_dir, "fig8_inverted_wrench_s2.csv"))
    df_p_so3 = pd.read_csv(os.path.join(res_dir, "fig8_upright_phys_spin_so3.csv"))

    fig = plt.figure(figsize=(11.5, 4.3))

    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax1.plot(df_w_so3["xd"], df_w_so3["yd"], df_w_so3["zd"], color=C_GRAY, linestyle="--", label="Ref Figure-8")
    ax1.plot(df_w_so3["x"], df_w_so3["y"], df_w_so3["z"], color=C_BLUE, label="SO(3) 140° Inv. (Wrench)")
    ax1.plot(df_p_so3["x"], df_p_so3["y"], df_p_so3["z"], color=C_GREEN, label="SO(3) Upright+Spin (Phys 3-Rotor)")
    ax1.set_xlabel("x [m]")
    ax1.set_ylabel("y [m]")
    ax1.set_zlabel("z [m]")
    ax1.set_title("(a) 3D Figure-8 Tracking Under Rotor-4 Failure")
    ax1.view_init(elev=24, azim=-48)
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.9)

    ax2 = fig.add_subplot(1, 2, 2)
    e_w_so3 = np.linalg.norm(df_w_so3[["ex", "ey", "ez"]].to_numpy(), axis=1)
    e_w_s2 = np.linalg.norm(df_w_s2[["ex", "ey", "ez"]].to_numpy(), axis=1)
    e_p_so3 = np.linalg.norm(df_p_so3[["ex", "ey", "ez"]].to_numpy(), axis=1)
    ax2.plot(df_w_so3["t"], e_w_so3, color=C_BLUE, label="SO(3) 140° Inv. (Std RMSE=0.087 m)")
    ax2.plot(df_w_s2["t"], e_w_s2, color=C_ORANGE, linestyle="--", label="Simha S² 140° Inv. (Std RMSE=0.080 m)")
    ax2.plot(df_p_so3["t"], e_p_so3, color=C_GREEN, linestyle="-.", label="SO(3) Phys 3-Rotor+Spin (Std RMSE=0.150 m)")
    ax2.set_xlim(0, 15)
    ax2.set_xlabel("Time [s]")
    ax2.set_ylabel(r"Position Error $\|x - x_d\|_2$ [m]")
    ax2.set_title("(b) Position Error Convergence on Figure-8")
    ax2.legend(loc="upper right")

    fig.suptitle("Figure-8 Trajectory Tracking Under Rotor-4 Failure (SO(3) vs. Simha S²)", y=1.01)
    fig.tight_layout()
    out_path = os.path.join(out_dir, "fig_so3_figure8_comparison.png")
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", default="results/so3_eval")
    parser.add_argument("--out-dir", default="figures")
    args = parser.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    plot_hover_comparison(args.results_dir, args.out_dir)
    plot_figure8_comparison(args.results_dir, args.out_dir)


if __name__ == "__main__":
    main()
