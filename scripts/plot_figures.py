#!/usr/bin/env python3
"""
Generate all numerical simulation figures (Figs. 3-19) and quantitative summary table
reproducing Simha & Ambroziak (Scientific Reports, 2025, DOI: 10.1038/s41598-025-26264-x).
"""

import argparse
import json
import os
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

RAD2DEG = 180.0 / np.pi

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "lines.linewidth": 1.4,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

C_BLUE = "#0072BD"
C_ORANGE = "#D95319"
C_YELLOW = "#EDB120"
C_RED = "#D92121"


def save_fig(fig, out_dir, filename):
    path = os.path.join(out_dir, filename)
    fig.savefig(path)
    plt.close(fig)
    print(f"  saved {filename}")
    return path


def plot_fig03_shapes(res_dir, plot_dir):
    shapes = [
        ("shape_line.csv", "(a) Straight line"),
        ("shape_arc.csv", "(b) Parabolic arc"),
        ("shape_circle.csv", "(c) Circle"),
        ("nominal_figure8.csv", "(d) Figure-of-8"),
    ]
    fig = plt.figure(figsize=(10.5, 7.6))
    for idx, (csv_name, title) in enumerate(shapes, start=1):
        df = pd.read_csv(os.path.join(res_dir, csv_name))
        ax = fig.add_subplot(2, 2, idx, projection="3d")
        ax.plot(df["x"], df["y"], df["z"], color=C_BLUE, label=r"$x(t)$")
        ax.plot(df["xd"], df["yd"], df["zd"], color=C_RED, linestyle="-", linewidth=1.3, label=r"$x_d(t)$")
        ax.set_xlabel(r"$x_1$ [m]")
        ax.set_ylabel(r"$x_2$ [m]")
        ax.set_zlabel(r"$x_3$ [m]")
        ax.set_title(title)
        ax.set_xlim(-2.2, 2.2)
        ax.set_ylim(-2.2, 2.2)
        ax.set_zlim(4.4, 6.2)
        ax.view_init(elev=22, azim=-50)
        ax.legend(loc="best")
    fig.suptitle("Fig. 3: Lissajous Trajectory Shapes Under Single-Rotor Failure", y=0.98)
    fig.tight_layout()
    save_fig(fig, plot_dir, "fig03_lissajous_shapes.png")


def plot_trajectory_suite(df, prefix_nums, label_desc, plot_dir):
    n_traj, n_err, n_att, n_inp = prefix_nums
    t = df["t"].to_numpy()

    # --- Fig 4 / 10 / 14: 3D trajectory + position vs time ---
    fig = plt.figure(figsize=(11.5, 4.3))
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    ax1.plot(df["x"], df["y"], df["z"], color=C_BLUE, label=r"$x(t)$")
    ax1.plot(df["xd"], df["yd"], df["zd"], color=C_RED, label=r"$x_d(t)$")
    ax1.set_xlabel(r"$x_1$ [m]")
    ax1.set_ylabel(r"$x_2$ [m]")
    ax1.set_zlabel(r"$x_3$ [m]")
    ax1.set_title(f"(a) 3D trajectory ({label_desc})")
    ax1.view_init(elev=22, azim=-48)
    ax1.legend(loc="best")

    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot(t, df["x"], color=C_BLUE, label=r"$x$")
    ax2.plot(t, df["xd"], color=C_BLUE, linestyle="--", label=r"$x_d$")
    ax2.plot(t, df["y"], color=C_ORANGE, label=r"$y$")
    ax2.plot(t, df["yd"], color=C_ORANGE, linestyle="--", label=r"$y_d$")
    ax2.plot(t, df["z"], color=C_YELLOW, label=r"$z$")
    ax2.plot(t, df["zd"], color=C_YELLOW, linestyle="--", label=r"$z_d$")
    ax2.set_xlim(0, t[-1])
    ax2.set_xlabel("time [s]")
    ax2.set_ylabel("Position [m]")
    ax2.set_title(f"(b) Position vs. time ({label_desc})")
    ax2.legend(loc="right", ncol=2)
    fig.suptitle(f"Fig. {n_traj}: Trajectory Tracking Performance ({label_desc})", y=1.01)
    fig.tight_layout()
    save_fig(fig, plot_dir, f"fig{n_traj:02d}_{label_desc.lower().replace(' ', '_')}_trajectory.png")

    # --- Fig 5 / 11 / 15: Position error + reduced attitude error Psi ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 3.8))
    ax1.plot(t, df["ex"], color=C_BLUE, label=r"$e_{x_1}$")
    ax1.plot(t, df["ey"], color=C_ORANGE, label=r"$e_{x_2}$")
    ax1.plot(t, df["ez"], color=C_YELLOW, label=r"$e_{x_3}$")
    ax1.set_xlim(0, t[-1])
    ax1.set_xlabel("time [s]")
    ax1.set_ylabel(r"$x(t) - x_d(t)$ [m]")
    ax1.set_title("(a) Position tracking error")
    ax1.legend(loc="upper right")

    ax2.plot(t, df["psi"], color=C_BLUE)
    ax2.set_xlim(0, t[-1])
    ax2.set_ylim(-0.05, 2.05)
    ax2.set_xlabel("time [s]")
    ax2.set_ylabel(r"$\Psi(q, q_d)$ [-]")
    ax2.set_title("(b) Reduced attitude error")
    fig.suptitle(f"Fig. {n_err}: Tracking Errors ({label_desc})", y=1.01)
    fig.tight_layout()
    save_fig(fig, plot_dir, f"fig{n_err:02d}_{label_desc.lower().replace(' ', '_')}_errors.png")

    # --- Fig 6 / 12 / 16: Angular velocities + Euler angles ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 3.8))
    ax1.plot(t, df["wx"] * RAD2DEG, color=C_BLUE, label=r"$\Omega_1$")
    ax1.plot(t, df["wy"] * RAD2DEG, color=C_ORANGE, label=r"$\Omega_2$")
    ax1.plot(t, df["wz"] * RAD2DEG, color=C_YELLOW, label=r"$\Omega_3$")
    ax1.set_xlim(0, t[-1])
    ax1.set_xlabel("time [s]")
    ax1.set_ylabel(r"$\Omega(t)$ [deg/s]")
    ax1.set_title("(a) Body angular velocities")
    ax1.legend(loc="upper right")

    ax2.plot(t, df["roll"] * RAD2DEG, color=C_BLUE, label="Roll")
    ax2.plot(t, df["pitch"] * RAD2DEG, color=C_ORANGE, label="Pitch")
    ax2.plot(t, df["yaw"] * RAD2DEG, color=C_YELLOW, label="Yaw", linewidth=1.0)
    ax2.set_xlim(0, t[-1])
    ax2.set_ylim(-195, 195)
    ax2.set_xlabel("time [s]")
    ax2.set_ylabel("Euler angles [deg]")
    ax2.set_title("(b) Roll, Pitch, and Yaw angles")
    ax2.legend(loc="upper right")
    fig.suptitle(f"Fig. {n_att}: Attitude Dynamics ({label_desc})", y=1.01)
    fig.tight_layout()
    save_fig(fig, plot_dir, f"fig{n_att:02d}_{label_desc.lower().replace(' ', '_')}_attitude.png")

    # --- Fig 7 / 13 / 17: Commanded torques + rotor thrusts ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 3.8))
    ax1.plot(t, df["M1_cmd"], color=C_BLUE, label=r"Roll ($M_1$)")
    ax1.plot(t, df["M2_cmd"], color=C_ORANGE, label=r"Pitch ($M_2$)")
    ax1.plot(t, df["M3_act"], color=C_YELLOW, label=r"Yaw ($M_3$)")
    ax1.set_xlim(0, t[-1])
    ax1.set_xlabel("time [s]")
    ax1.set_ylabel("Torque [Nm]")
    ax1.set_title("(a) Control torques")
    ax1.legend(loc="upper right")

    ax2.plot(t, df["T1"], color=C_BLUE, label=r"$T_1$")
    ax2.plot(t, df["T2"], color=C_ORANGE, label=r"$T_2$")
    ax2.plot(t, df["T3"], color=C_YELLOW, label=r"$T_3$")
    ax2.set_xlim(0, t[-1])
    ax2.set_ylim(-0.5, 20.8)
    ax2.set_xlabel("time [s]")
    ax2.set_ylabel("Thrust [N]")
    ax2.set_title(r"(b) Rotor thrusts $T_1, T_2, T_3$ ($T_4 \equiv 0$)")
    ax2.legend(loc="upper right")
    fig.suptitle(f"Fig. {n_inp}: Control Inputs ({label_desc})", y=1.01)
    fig.tight_layout()
    save_fig(fig, plot_dir, f"fig{n_inp:02d}_{label_desc.lower().replace(' ', '_')}_inputs.png")


def plot_fig09_disturbances(df_sin, df_sto, plot_dir):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 3.6))
    ax1.plot(df_sin["t"], df_sin["dx"], color=C_BLUE, label=r"$x$")
    ax1.plot(df_sin["t"], df_sin["dy"], color=C_ORANGE, label=r"$y$")
    ax1.plot(df_sin["t"], df_sin["dz"], color=C_YELLOW, label=r"$z$")
    ax1.set_xlim(0, df_sin["t"].iloc[-1])
    ax1.set_ylim(-4.0, 4.0)
    ax1.set_xlabel("time [s]")
    ax1.set_ylabel("Disturbance [N]")
    ax1.set_title(r"(a) Sinusoidal disturbance $A=[0,3,1]$ N")
    ax1.legend(loc="upper right")

    ax2.plot(df_sto["t"], df_sto["dx"], color=C_BLUE, label=r"$x$", linewidth=1.0)
    ax2.plot(df_sto["t"], df_sto["dy"], color=C_ORANGE, label=r"$y$", linewidth=1.0)
    ax2.plot(df_sto["t"], df_sto["dz"], color=C_YELLOW, label=r"$z$", linewidth=1.0)
    ax2.set_xlim(0, df_sto["t"].iloc[-1])
    ax2.set_xlabel("time [s]")
    ax2.set_ylabel("Disturbance [N]")
    ax2.set_title("(b) Stochastic turbulence and gust model")
    ax2.legend(loc="upper right")
    fig.suptitle("Fig. 9: External Disturbance Force Models", y=1.01)
    fig.tight_layout()
    save_fig(fig, plot_dir, "fig09_disturbance_models.png")


def plot_monte_carlo(csv_path, fig_num, title_suffix, out_name, plot_dir):
    df = pd.read_csv(csv_path)
    trials = sorted(df["trial"].unique())
    t = df[df["trial"] == trials[0]]["t"].to_numpy()
    n_t = len(t)
    n_tr = len(trials)

    axes_cols = [("ex", r"$|x - x_d|$ [m]"), ("ey", r"$|y - y_d|$ [m]"), ("ez", r"$|z - z_d|$ [m]")]
    fig, axs = plt.subplots(3, 1, figsize=(8.2, 6.8), sharex=True)

    for ax, (col, ylabel) in zip(axs, axes_cols):
        mat = np.zeros((n_tr, n_t))
        for i, tr in enumerate(trials):
            mat[i, :] = np.abs(df[df["trial"] == tr][col].to_numpy())
        p05 = np.percentile(mat, 5, axis=0)
        p50 = np.percentile(mat, 50, axis=0)
        p95 = np.percentile(mat, 95, axis=0)

        ax.fill_between(t, p05, p95, color="#87CEFA", alpha=0.45, label="5–95% percentile")
        for i in range(n_tr):
            ax.plot(t, mat[i, :], color="#888888", linewidth=0.5, alpha=0.45,
                    label="All trials" if i == 0 else None)
        for j, ex_idx in enumerate([0, n_tr // 2, n_tr - 1]):
            ax.plot(t, mat[ex_idx, :], color="#333333", linewidth=0.9, alpha=0.85,
                    label="Example trials" if j == 0 else None)
        ax.plot(t, p50, color="#0000FF", linewidth=1.8, label="Median")
        ax.set_ylabel(ylabel)
        ax.set_xlim(0, t[-1])
        ax.set_ylim(bottom=0.0)

    axs[0].legend(loc="upper right", framealpha=0.92)
    axs[-1].set_xlabel("time [s]")
    fig.suptitle(f"Fig. {fig_num}: Monte Carlo Envelope under ±50% Mass Uncertainty ({title_suffix})", y=0.995)
    fig.tight_layout()
    save_fig(fig, plot_dir, out_name)


def plot_fig18_hover(df, plot_dir):
    t = df["t"].to_numpy()
    fig = plt.figure(figsize=(11.2, 6.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    # (a) Body angular rates
    ax1.plot(t, df["wx"] * RAD2DEG, color=C_BLUE, label=r"$\Omega_1$")
    ax1.plot(t, df["wy"] * RAD2DEG, color=C_ORANGE, label=r"$\Omega_2$")
    ax1.plot(t, df["wz"] * RAD2DEG, color=C_YELLOW, label=r"$\Omega_3$")
    ax1.axvline(10.0, color=C_RED, linestyle="--", linewidth=1.2)
    ax1.text(9.6, ax1.get_ylim()[0] + 0.08 * (ax1.get_ylim()[1] - ax1.get_ylim()[0]),
             "Motor Fault ON", color=C_RED, rotation=90, va="bottom", ha="right", fontsize=8.5, fontweight="bold")
    ax1.set_xlim(0, 25)
    ax1.set_xlabel("time [s]")
    ax1.set_ylabel("Angular speeds [deg/s]")
    ax1.set_title("(a) Body angular rates during hover & single-motor loss")
    ax1.legend(loc="upper left")

    # (b) Euler angles (unwrapped yaw matching Fig. 18b)
    roll_deg = df["roll"] * RAD2DEG
    pitch_deg = df["pitch"] * RAD2DEG
    yaw_deg = df["yaw_unwrapped"] * RAD2DEG
    ax2.plot(t, roll_deg, color=C_BLUE, label=r"Roll ($\phi$)")
    ax2.plot(t, pitch_deg, color=C_ORANGE, label=r"Pitch ($\theta$)")
    ax2.plot(t, yaw_deg, color=C_YELLOW, label=r"Yaw ($\psi$)")
    ax2.axvline(10.0, color=C_RED, linestyle="--", linewidth=1.2)
    ax2.set_xlim(0, 25)
    ax2.set_xlabel("time [s]")
    ax2.set_ylabel("Euler angles [deg]")
    ax2.set_title("(b) Roll, pitch, yaw angles during hover & single-motor loss")
    ax2.legend(loc="upper left")

    # Zoomed inset at t in [10, 12] s
    ax_ins = inset_axes(ax2, width="40%", height="40%", loc="center right", borderpad=1.2)
    mask = (t >= 10.0) & (t <= 12.0)
    ax_ins.plot(t[mask], roll_deg[mask], color=C_BLUE, linewidth=1.1)
    ax_ins.plot(t[mask], pitch_deg[mask], color=C_ORANGE, linewidth=1.1)
    ax_ins.plot(t[mask], yaw_deg[mask], color=C_YELLOW, linewidth=1.1)
    ax_ins.set_xlim(10.0, 12.0)
    ax_ins.tick_params(labelsize=7.5)
    ax_ins.set_title("t ∈ [10, 12] s", fontsize=8)

    # (c) Altitude profile
    ax3.plot(t, df["z"], color="#111111", linewidth=1.6, label=r"Altitude $z(t)$")
    ax3.plot(t, df["zd"], color="#666666", linestyle=":", linewidth=1.2, label=r"Reference $z_d(t)$")
    ax3.axvline(10.0, color=C_RED, linestyle="--", linewidth=1.2)
    ax3.text(9.75, 0.2, "Motor Fault ON", color=C_RED, rotation=90, va="bottom", ha="right",
             fontsize=8.5, fontweight="bold")
    ax3.set_xlim(0, 25)
    ax3.set_ylim(0, 2.55)
    ax3.set_xlabel("time [s]")
    ax3.set_ylabel("Altitude [m]")
    ax3.set_title("(c) Altitude profile for the hover scenario with sudden motor-4 failure at t = 10 s")
    ax3.legend(loc="lower right")

    fig.suptitle("Fig. 18: Single-Motor Failure in Hover Scenario (PID → Geometric FTC Switch)", y=0.98)
    fig.subplots_adjust(left=0.07, right=0.97, top=0.90, bottom=0.08, wspace=0.25, hspace=0.36)
    save_fig(fig, plot_dir, "fig18_hover_fault.png")


def write_metrics_table(res_dir):
    json_path = os.path.join(res_dir, "metrics_summary.json")
    with open(json_path) as f:
        metrics = json.load(f)

    lines = [
        "# Quantitative Reproduction Metrics Summary",
        "",
        "| Scenario | Steady Pos RMSE [m] | Max Pos Err [m] | Final $\\Psi$ [-] | Max $|\\Omega_3|$ [deg/s] | Max Thrust [N] | Max $\\|R^T R - I\\|_F$ |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for m in metrics:
        lines.append(
            f"| `{m['name']}` | {m['rmse_pos_steady']:.4f} | {m['max_pos_err']:.4f} | "
            f"{m['final_psi']:.5f} | {m['max_omega3_deg']:.1f} | {m['max_thrust']:.2f} | "
            f"{m['max_ortho_err']:.2e} |"
        )
    out_md = os.path.join(res_dir, "metrics_table.md")
    with open(out_md, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"  saved metrics_table.md")
    print("\n".join(lines))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", default="results")
    parser.add_argument("--curated-dir", default="figures")
    args = parser.parse_args()

    res_dir = args.results_dir
    plot_dir = os.path.join(res_dir, "plots")
    os.makedirs(plot_dir, exist_ok=True)
    os.makedirs(args.curated_dir, exist_ok=True)

    print("Generating Figs. 3-19 from C++ simulation logs...")
    plot_fig03_shapes(res_dir, plot_dir)

    df_nom = pd.read_csv(os.path.join(res_dir, "nominal_figure8.csv"))
    plot_trajectory_suite(df_nom, (4, 5, 6, 7), "No Disturbance", plot_dir)

    plot_monte_carlo(os.path.join(res_dir, "mc_nodist.csv"), 8,
                     "No External Disturbances", "fig08_mc_nodist.png", plot_dir)

    df_sin = pd.read_csv(os.path.join(res_dir, "sinusoid_figure8.csv"))
    df_sto = pd.read_csv(os.path.join(res_dir, "stochastic_figure8.csv"))
    plot_fig09_disturbances(df_sin, df_sto, plot_dir)

    plot_trajectory_suite(df_sin, (10, 11, 12, 13), "Sinusoidal Disturbance", plot_dir)
    plot_trajectory_suite(df_sto, (14, 15, 16, 17), "Stochastic Disturbance", plot_dir)

    df_hov = pd.read_csv(os.path.join(res_dir, "hover_fault.csv"))
    plot_fig18_hover(df_hov, plot_dir)

    plot_monte_carlo(os.path.join(res_dir, "mc_dist.csv"), 19,
                     "Sinusoidal Disturbance", "fig19_mc_dist.png", plot_dir)

    write_metrics_table(res_dir)

    # Copy curated representative figures for GitHub README display
    curated = [
        "fig03_lissajous_shapes.png",
        "fig04_no_disturbance_trajectory.png",
        "fig05_no_disturbance_errors.png",
        "fig06_no_disturbance_attitude.png",
        "fig08_mc_nodist.png",
        "fig10_sinusoidal_disturbance_trajectory.png",
        "fig14_stochastic_disturbance_trajectory.png",
        "fig18_hover_fault.png",
        "fig19_mc_dist.png",
    ]
    for fname in curated:
        shutil.copy2(os.path.join(plot_dir, fname), os.path.join(args.curated_dir, fname))
    print(f"Copied {len(curated)} curated showcase figures to {args.curated_dir}/")


if __name__ == "__main__":
    main()
