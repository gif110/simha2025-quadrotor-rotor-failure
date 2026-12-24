# Nonlinear Control of Quadrotor UAV Under Rotor Failure (Scientific Reports 2025)

C++17 + Eigen3 + Python reproduction of:

> **Ashutosh Simha & Leszek Ambroziak**, *"Nonlinear control of quadrotor UAV under rotor failure for robust trajectory tracking"*, *Scientific Reports* **15**, 42243 (2025). DOI: [10.1038/s41598-025-26264-x](https://doi.org/10.1038/s41598-025-26264-x) (Open Access: `PMC12658269`).

![3D Inverted Recovery & Figure-8 Tracking Animation](figures/inverted_recovery_figure8.gif)

## Highlights

- **Decoupled C++17 Controller Library (`simha2025_core`)**: Zero simulation/IO dependencies inside `GeometricFtcController`, `PidHoverController`, `ControlAllocator`, and `so3_math` for straightforward future ROS/PX4/embedded migration.
- **Exact Two-Stage Geometric Control Law (Algorithm 1, Eqs. 10–43)**:
  - **Stage 2 (Outer Loop on $\text{SE}(3)$)**: Nested $C^2$ smooth linear saturation position feedback $\bar{\sigma}(e_x, e_v)$ with exact analytical derivatives $(\dot{q}_d, \ddot{q}_d)$ and bounded thrust.
  - **Stage 1 (Inner Loop on $\text{SO}(3) \to \mathbb{S}^2$)**: Reduced-attitude error $\Psi(q, q_d) = 2 - \sqrt{2(1 + q_d^T q)}$, parallel transport map $\mathcal{T}_{\mathbb{S}^2}(q, q_d)\cdot \dot{q}_d$, exact spinning-frame $\dot{\Omega}_d$, Coriolis compensation $f_J(\Omega)$, and boundary-layer robust term $U_\Delta$.
- **Lie-Group Geometric RK4 Integrator**: Integrates $R \in \text{SO}(3)$ via Rodrigues exponential map $\exp(\hat{\phi})$, preserving $\|R^T R - I\|_F < 10^{-14}$ even under sustained $>300\text{ deg/s}$ yaw spinning.
- **Complete 6-Scenario Reproduction (Figs. 3–19)**:
  1. Lissajous shape family (line, arc, circle, figure-8; **Fig. 3**) & disturbance-free $140^\circ$ inverted recovery (**Figs. 4–7**)
  2. Monte Carlo robustness under $\pm 50\%$ mass variation ($N=30$, no disturbance; **Fig. 8**)
  3. Sinusoidal external disturbance $A=[0,3,1]\text{ N}$ at $1\text{ Hz}$ (**Figs. 9a, 10–13**)
  4. Stochastic turbulence + low-frequency drift + Poisson gusts + translational drag (**Figs. 9b, 14–17**)
  5. Hover takeoff with sudden Rotor 4 failure at $t=10\text{ s}$ (4-rotor PID $\to$ 3-rotor geometric FTC; **Fig. 18**)
  6. Monte Carlo robustness under $\pm 50\%$ mass variation ($N=30$) with sinusoidal disturbance (**Fig. 19**)
- **Optional Realism Switches (OFF by default)**: Test discrete control frequencies (`--ctrl-hz`), first-order motor lag (`--motor-tau`), fault-detection latency (`--fault-delay`), and Gaussian state/gyro noise (`--noise-pos`, `--noise-vel`, `--noise-omega`).

## Directory Layout

```text
simha2025-quadrotor-rotor-failure/
├── CMakeLists.txt
├── run_all.sh                        # One-command build + CTest + simulate + plot + GIF
├── include/simha2025/                # Public C++17 headers
├── src/                              # Core library + simha2025_sim CLI
├── tests/test_simha2025.cpp          # CTest mathematical invariants & regression suite
├── scripts/
│   ├── plot_figures.py               # Generates Figs. 3–19 + quantitative summary table
│   └── make_animation.py             # Generates 3D flight GIF animation
├── figures/                          # Curated showcase figures & GIF (tracked in Git)
└── results/                          # Generated CSV logs & full plots (.gitignored)
```

## Quick Start

### Dependencies

- `g++` (C++17), `cmake` >= 3.10, `libeigen3-dev` >= 3.3
- `python3` with `numpy`, `pandas`, `matplotlib`, `pillow`

### Build, Test, Simulate & Plot

Run everything (configure, build, CTest, all 6 simulation scenarios, Figs. 3–19, and 3D GIF):

```bash
chmod +x run_all.sh
./run_all.sh
```

Or run individual scenarios / optional realism experiments directly:

```bash
# Example: discrete 250 Hz controller update rate on nominal figure-8
./build/simha2025_sim --scenario nominal --ctrl-hz 250

# Example: hover fault with 100 ms fault-detection delay and 5 ms motor lag
./build/simha2025_sim --scenario hover --fault-delay 0.10 --motor-tau 0.005
```

## Quantitative Verification Summary

| Scenario | Steady Pos RMSE [m] | Max Pos Err [m] | Final $\Psi$ [-] | Max $|\Omega_3|$ [deg/s] | Max $\|R^T R - I\|_F$ |
|---|---:|---:|---:|---:|---:|
| `shape_line` (Fig. 3a) | 0.0425 | 3.0473 | 0.00301 | 268.3 | 3.26e-15 |
| `shape_arc` (Fig. 3b) | 0.0831 | 2.3509 | 0.00721 | 335.2 | 2.44e-15 |
| `shape_circle` (Fig. 3c) | 0.0409 | 2.4261 | 0.00299 | 267.3 | 2.62e-15 |
| `nominal_figure8` (Figs. 4–7) | 0.0799 | 2.6330 | 0.00512 | 317.2 | 2.67e-15 |
| `sinusoid_figure8` (Figs. 10–13) | 0.1198 | 2.4713 | 0.00959 | 330.0 | 2.46e-15 |
| `stochastic_figure8` (Figs. 14–17) | 0.6713 | 2.5830 | 0.00634 | 308.5 | 2.64e-15 |
| `hover_fault` (Fig. 18) | 0.0640 | 0.0969 | 0.00632 | 325.0 | 4.80e-15 |
| `mc_nodist` (Fig. 8, $N=30$) | 0.0841 | 2.9704 | — | — | 3.97e-15 |
| `mc_dist` (Fig. 19, $N=30$) | 0.1344 | 2.7772 | — | — | 3.15e-15 |

## Showcase Figures

| Trajectory Tracking (Fig. 4) | Tracking Errors (Fig. 5) |
|---|---|
| ![Fig 4](figures/fig04_no_disturbance_trajectory.png) | ![Fig 5](figures/fig05_no_disturbance_errors.png) |

| Monte Carlo No Dist. (Fig. 8) | Hover Motor-4 Failure (Fig. 18) |
|---|---|
| ![Fig 8](figures/fig08_mc_nodist.png) | ![Fig 18](figures/fig18_hover_fault.png) |
