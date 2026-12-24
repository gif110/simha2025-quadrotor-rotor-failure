#!/usr/bin/env python3
"""
Render a 3D flight animation (GIF) of the quadrotor recovering from a 140 deg
inverted pose and tracking the figure-8 Lissajous trajectory under complete
single-rotor failure (Rotor 4 disabled).
"""

import argparse
import os
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", default="results/nominal_figure8.csv")
    parser.add_argument("--out", default="results/plots/inverted_recovery_figure8.gif")
    parser.add_argument("--curated-out", default="figures/inverted_recovery_figure8.gif")
    parser.add_argument("--fps", type=int, default=20)
    parser.add_argument("--stride", type=int, default=5)  # 100 Hz CSV / 5 = 20 fps real-time
    args = parser.parse_args()

    df = pd.read_csv(args.csv)
    idx = np.arange(0, len(df), args.stride)
    if idx[-1] != len(df) - 1:
        idx = np.append(idx, len(df) - 1)

    t = df["t"].to_numpy()
    pos = df[["x", "y", "z"]].to_numpy()
    ref = df[["xd", "yd", "zd"]].to_numpy()
    err_norm = np.linalg.norm(df[["ex", "ey", "ez"]].to_numpy(), axis=1)
    psi = df["psi"].to_numpy()
    wz_deg = df["wz"].to_numpy() * (180.0 / np.pi)
    thrusts = df[["T1", "T2", "T3", "T4"]].to_numpy()
    Rmats = df[["R00", "R01", "R02", "R10", "R11", "R12", "R20", "R21", "R22"]].to_numpy().reshape(-1, 3, 3)

    # X-configuration rotor positions in body frame (visual scale = 0.55 m arm for clear 3D view)
    arm_vis = 0.42
    rotor_body = np.array([
        [+arm_vis, +arm_vis, 0.0],  # Rotor 1 (active)
        [-arm_vis, +arm_vis, 0.0],  # Rotor 2 (active)
        [-arm_vis, -arm_vis, 0.0],  # Rotor 3 (active)
        [+arm_vis, -arm_vis, 0.0],  # Rotor 4 (FAILED)
    ])

    fig = plt.figure(figsize=(9.6, 4.6), dpi=88)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1.0])
    ax3d = fig.add_subplot(gs[:, 0], projection="3d")
    ax_err = fig.add_subplot(gs[0, 1])
    ax_psi = fig.add_subplot(gs[1, 1])

    # Static reference curve in 3D
    ax3d.plot(ref[:, 0], ref[:, 1], ref[:, 2], color="#D92121", linestyle="--",
              linewidth=1.2, alpha=0.65, label="Reference figure-8")
    trail_line, = ax3d.plot([], [], [], color="#0072BD", linewidth=1.8, label="Quadrotor path")
    arm13_line, = ax3d.plot([], [], [], color="#222222", linewidth=2.6)
    arm24_line, = ax3d.plot([], [], [], color="#222222", linewidth=2.6)
    thrust_vec, = ax3d.plot([], [], [], color="#16A34A", linewidth=2.2, label=r"Thrust axis $q=Re_3$")
    active_scat = ax3d.scatter([], [], [], s=55, c="#0284C7", depthshade=False, label="Active rotors (1–3)")
    dead_scat = ax3d.scatter([], [], [], s=75, c="#DC2626", marker="x", linewidths=2.5,
                             depthshade=False, label="Failed rotor 4")
    ref_dot, = ax3d.plot([], [], [], marker="o", markersize=5, color="#D92121")

    ax3d.set_xlim(-2.6, 2.6)
    ax3d.set_ylim(-2.6, 2.6)
    ax3d.set_zlim(4.2, 6.4)
    ax3d.set_xlabel("x [m]")
    ax3d.set_ylabel("y [m]")
    ax3d.set_zlabel("z [m]")
    ax3d.view_init(elev=24, azim=-48)
    ax3d.legend(loc="upper left", fontsize=8)
    title_txt = ax3d.set_title("")

    # Right panels
    ax_err.plot(t, err_norm, color="#CBD5E1", linewidth=1.0)
    err_line, = ax_err.plot([], [], color="#0072BD", linewidth=1.8)
    err_dot, = ax_err.plot([], [], "o", color="#0072BD", markersize=5)
    ax_err.set_xlim(0, t[-1])
    ax_err.set_ylim(0, max(2.8, np.max(err_norm) * 1.05))
    ax_err.set_ylabel(r"$\|e_x(t)\|_2$ [m]")
    ax_err.set_title("Position Tracking Error Norm")
    ax_err.grid(True, alpha=0.3)

    ax_psi.plot(t, psi, color="#CBD5E1", linewidth=1.0)
    psi_line, = ax_psi.plot([], [], color="#D95319", linewidth=1.8)
    psi_dot, = ax_psi.plot([], [], "o", color="#D95319", markersize=5)
    ax_psi.set_xlim(0, t[-1])
    ax_psi.set_ylim(-0.05, 2.05)
    ax_psi.set_xlabel("time [s]")
    ax_psi.set_ylabel(r"$\Psi(q, q_d)$ [-]")
    ax_psi.set_title("Reduced Attitude Error Function")
    ax_psi.grid(True, alpha=0.3)

    fig.suptitle("Simha & Ambroziak (2025): Inverted Recovery & Figure-8 Tracking (Rotor 4 Failed)",
                 fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])

    def update(frame_i):
        k = idx[frame_i]
        p = pos[k]
        R = Rmats[k]
        r_world = p + (R @ rotor_body.T).T

        # Trail
        trail_line.set_data(pos[:k + 1, 0], pos[:k + 1, 1])
        trail_line.set_3d_properties(pos[:k + 1, 2])

        # Quadrotor X arms (1-3 and 2-4)
        arm13_line.set_data([r_world[0, 0], r_world[2, 0]], [r_world[0, 1], r_world[2, 1]])
        arm13_line.set_3d_properties([r_world[0, 2], r_world[2, 2]])
        arm24_line.set_data([r_world[1, 0], r_world[3, 0]], [r_world[1, 1], r_world[3, 1]])
        arm24_line.set_3d_properties([r_world[1, 2], r_world[3, 2]])

        # Active & failed rotors
        active_scat._offsets3d = (r_world[:3, 0], r_world[:3, 1], r_world[:3, 2])
        dead_scat._offsets3d = ([r_world[3, 0]], [r_world[3, 1]], [r_world[3, 2]])

        # Thrust axis arrow line (length 0.7 m)
        q_tip = p + 0.70 * R[:, 2]
        thrust_vec.set_data([p[0], q_tip[0]], [p[1], q_tip[1]])
        thrust_vec.set_3d_properties([p[2], q_tip[2]])

        ref_dot.set_data([ref[k, 0]], [ref[k, 1]])
        ref_dot.set_3d_properties([ref[k, 2]])

        # Slow camera orbit for clear 3D depth perception
        ax3d.view_init(elev=24, azim=-48 + 0.12 * frame_i)

        title_txt.set_text(
            f"t = {t[k]:4.2f} s | Ω₃ = {wz_deg[k]:+5.0f} deg/s | "
            f"T=[{thrusts[k,0]:.1f}, {thrusts[k,1]:.1f}, {thrusts[k,2]:.1f}, 0] N"
        )

        err_line.set_data(t[:k + 1], err_norm[:k + 1])
        err_dot.set_data([t[k]], [err_norm[k]])
        psi_line.set_data(t[:k + 1], psi[:k + 1])
        psi_dot.set_data([t[k]], [psi[k]])
        return (trail_line, arm13_line, arm24_line, thrust_vec, ref_dot, err_line, err_dot, psi_line, psi_dot)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    anim = FuncAnimation(fig, update, frames=len(idx), interval=1000 // args.fps, blit=False)
    print(f"Rendering {len(idx)} frames to {args.out} ...")
    anim.save(args.out, writer=PillowWriter(fps=args.fps))
    plt.close(fig)

    # Optimize GIF palette (64 colors) for fast loading & GitHub compatibility
    from PIL import Image
    with Image.open(args.out) as im:
        frames = []
        try:
            while True:
                frames.append(im.convert("RGB").quantize(colors=64, method=Image.MEDIANCUT))
                im.seek(im.tell() + 1)
        except EOFError:
            pass
    if frames:
        frames[0].save(
            args.out,
            save_all=True,
            append_images=frames[1:],
            optimize=True,
            duration=int(1000 / args.fps),
            loop=0,
        )

    if args.curated_out:
        os.makedirs(os.path.dirname(args.curated_out), exist_ok=True)
        shutil.copy2(args.out, args.curated_out)
    print(f"Animation saved to {args.out} ({os.path.getsize(args.out) / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
