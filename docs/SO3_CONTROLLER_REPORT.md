# 三旋翼 $\mathrm{SO}(3)$ 几何姿态控制器复现推进说明

对应论文：Ashutosh Simha & Leszek Ambroziak, *Nonlinear control of quadrotor UAV under rotor failure for robust trajectory tracking*, *Scientific Reports* **15**, 42243 (2025), DOI: `10.1038/s41598-025-26264-x` (`PMC12658269`)。  
对应仓库：`gif110/simha2025-quadrotor-rotor-failure`（不重写已验证的分配器、动力学与原有 $\mathbb{S}^2$ 控制器，以增量模块补齐显式 $\mathrm{SO}(3)$ 几何姿态控制器）。

---

## 1. 现有仓库代码盘点（已实现 vs. 缺失/差异）

- **已实现且已验证（本机 `g++` 编译复测 21/21 项 CTest 全通过，未重写）**：
  - `so3_math.{hpp,cpp}`：李代数映射 `hat`/`vee`、Rodrigues 指数映射 `expSO3`、SVD 投影 `projectSO3`、RPY 转换与正交误差度量。
  - `control_allocator.{hpp,cpp}`：四旋翼满秩分配与三旋翼约化分配 `allocateThreeRotors`（固定 $T_4\equiv0$，仅解 $[f,M_1,M_2]^T$、放弃 $M_3$，饱和时走力矩优先的盒约束 QP $[0,20]\mathrm{N}^3$）。
  - `geometric_ftc_controller.{hpp,cpp}`：论文原版 $\mathbb{S}^2$ 球面约化姿态控制器（外环嵌套平滑饱和 $\mathrm{SE}(3)$ 位置律 + 内环球面误差 $\Psi(q,q_d)=2-\sqrt{2(1+q_d^Tq)}$、平行移动 $\mathcal{T}_{\mathbb{S}^2}$ 与二维角速率误差 $e_\Omega\in\mathbb{R}^2$）。
  - `quadrotor_plant.{hpp,cpp}`、`pid_hover_controller.{hpp,cpp}`、`trajectory.{hpp,cpp}`、`disturbances.{hpp,cpp}`：含转子陀螺力矩 $g_r$ 与二次气动阻尼 $\tau_d=\|\Omega\|K_d\Omega$ 的李群 RK4 动力学及 6 组论文仿真脚本。
- **缺失项与代码实审发现的差异**：
  1. **缺显式 $\mathrm{SO}(3)$ 旋转矩阵几何姿态控制器**：现有 `GeometricFtcController` 直接在球面 $\mathbb{S}^2$ 上对推力轴 $q=Re_3$ 构造 $e_q$，未构造完整期望姿态矩阵 $R_d\in\mathrm{SO}(3)$，未计算李群姿态误差 $e_R=\frac{1}{2}(R_d^TR-R^TR_d)^\vee$ 及三维角速度误差 $e_\Omega=\Omega-R^TR_d\Omega_d$。
  2. **8 字倒飞链路绕开了物理正推力分配**：原 `sim_main.cpp` 中悬停失效（`runHoverFaultSim`）走真实三旋翼分配 `plant.step`，但 8 字倒飞（`runTrajectorySim`）调用 `plant.stepDirectWrench`，对 $f,M_1,M_2$ 直接施加控制指令（仅用分配推力算 $M_3,g_r$），规避了零初速下的 $T_2=\frac{M_2-M_1}{2d}\ge0$ 单边推力约束。
  3. **缺少真机低推重比“保姿态缓降”对照工况**：论文真机（Parrot Rolling Spider）三旋翼推力不足以悬停、仅保姿态缓降，原仓库未显式设置该推力受限对照。

---

## 2. 补齐的 $\mathrm{SO}(3)$ 几何姿态控制方法与公式-代码映射

新增独立模块 `include/simha2025/so3_geometric_controller.hpp`、`src/so3_geometric_controller.cpp`（并附纯 NumPy 轻量化版本 `so3_controller/so3_hover_numpy.py`），直接接入既有 `ControlAllocator::allocateThreeRotors`。

| 阶段 | 数学公式（放弃偏航的 $\mathrm{SO}(3)$ 几何控制） | 代码对应位置（`src/so3_geometric_controller.cpp`） |
|---|---|---|
| 外环期望推力 | $f_d=m_0\ddot{x}_d+m_0ge_3$，$\hat{f}=\bar{\sigma}(e_x,e_v)+f_d$，$b_{3d}=\frac{\hat{f}}{\|\hat{f}\|_2}$，$f=\max(0,\hat{f}^TRe_3)$ | `compute()` 外环 $\mathrm{SE}(3)$ 段落（L98–L130） |
| **期望姿态构造** | $v=b_3\times{b_{3d}}$，$c=b_3^Tb_{3d}$，$R_{\mathrm{align}}=I+\hat{v}+\frac{1}{1+c}\hat{v}^2$，$R_d=R_{\mathrm{align}}R\in\mathrm{SO}(3)$（反跖 $1+c\le10^{-8}$ 时绕 $b_1$ 转 $\pi$）；期望角速度 $\Omega_d=R_d^T(b_{3d}\times\dot{b}_{3d})$，$\dot{\Omega}_d^{\mathrm{ff}}=R_d^T(b_{3d}\times\ddot{b}_{3d})$ | `constructDesiredAttitude()`（L30–L44）与 `compute()`（L173–L186） |
| **$\mathrm{SO}(3)$ 姿态误差** | $e_R=\frac{1}{2}(R_d^TR-R^TR_d)^\vee\in\mathbb{R}^3$，$\Psi_{\mathrm{SO}(3)}=\frac{1}{2}\mathrm{tr}(I-R_d^TR)\in[0,2]$ | `computeAttitudeError()`（L53–L56）、`computeAttitudePsi()`（L63–L67） |
| **角速度误差** | $e_\Omega=\Omega-R^TR_d\Omega_d\in\mathbb{R}^3$ | `computeAngularVelocityError()`（L74–L79） |
| **三旋翼约化控制律** | $M_{\mathrm{full}}=-k_Re_R-k_\Omega{e_\Omega}+\Omega\times(J_0\Omega)-J_0(\hat{\Omega}R^TR_d\Omega_d-R^TR_d\dot{\Omega}_d^{\mathrm{ff}})$；放弃偏航输出 $M_{\mathrm{cmd}}=[\mathrm{sat}(M_{\mathrm{full},1}),\mathrm{sat}(M_{\mathrm{full},2}),0]^T$ | `compute()`（L207–L222），输出送入已验证 `allocateThreeRotors(f_cmd,M1,M2)` |

**关键设计说明（解决高速自旋下的偏航耦合失稳）**：4 号电机失效后机体以 $\Omega_3\approx330^\circ/\mathrm{s}$ 持续偏航自旋。若沿用传统固定航向向量 $b_{1c}=[1,0,0]^T$ 构造 $R_d$，当偏航角越过 $\pm90^\circ$ 时 $e_R$ 会因偏航大误差发生横滚/俯仰符号翻转而发散；采用最短测地线对齐 $R_d=R_{\mathrm{align}}(b_3\to{b_{3d}})R$ 后，严格满足 $R_de_3=b_{3d}$、$e_{R,3}\equiv0$ 以及李雅普诺夫运动学恒等式 $\frac{d}{dt}\Psi_{\mathrm{SO}(3)}=e_R^Te_\Omega$（单元测试误差 $<10^{-6}$）。

---

## 3. 仿真参数配置（与论文一致）

- **机体动力学（实际被控对象）**：$m=1.0\mathrm{kg}$，$g=9.81\mathrm{m/s}^2$，机臂长 $l=0.53\mathrm{m}$（X 型力臂 $d=l/\sqrt{2}\approx0.375\mathrm{m}$），耦合惯量阵 $J=[0.0972,0.0194,0.0195;0.0194,0.0974,0.0317;0.0195,0.0317,0.1584]\mathrm{kg\cdot{m}^2}$，转子惯量 $J_r=5\times10^{-5}\mathrm{kg\cdot{m}^2}$，升力系数 $C_l=3.2\times10^{-6}$，反扭系数 $C_d=0.008\mathrm{N\cdot{m}/N}$，气动阻尼 $K_d=\mathrm{diag}(0.7,0.7,1.4)\times10^{-4}$，单桨推力上限 $T_{\max}=20\mathrm{N}$（低推重比真机缓降对照取 $T_{\max}=4.3\mathrm{N}$，使对角两桨总推力 $2T_{\max}=8.6\mathrm{N}<mg$）。
- **$\mathrm{SO}(3)$ 控制器参数**：标称对角惯量 $J_0=\mathrm{diag}(0.081,0.0812,0.1320)\mathrm{kg\cdot{m}^2}$，$k_R=6.5\mathrm{N\cdot{m}}$，$k_\Omega=1.0\mathrm{N\cdot{m}\cdot{s}}$，外环 $k_1=2.0,k_2=1.0,a_1=2.5,b_1=3.2,a_2=7.0,b_2=8.5$，$M_{\max}=15\mathrm{N\cdot{m}}$；李群 RK4 步长 $\Delta{t}=1\mathrm{ms}$（C++）/ $2\mathrm{ms}$（NumPy），普通笔记本 CPU 单次全套仿真耗时 $<2\mathrm{s}$。

---

## 4. 4 号电机失效仿真结果与论文对照

| 工况场景 | 控制器与执行链路 | 失效后位置 RMSE [m] | 稳态位置 RMSE [m] | 最大 $\|\Omega_3\|$ [deg/s] | 最大倾角 [deg] | 是否发散 | 与论文对照说明 |
|---|---|---:|---:|---:|---:|:---:|---|
| 悬停 $t=10\mathrm{s}$ 断 4 号桨（40 s，保位置） | **新增 $\mathrm{SO}(3)$** + 真实 3 桨分配 | **0.0759** | **0.0853** | **330.2** | **8.1** | **否** | 对应论文仿真 Fig. 18：稳态保位置与高度（$z_{\min}=1.91\mathrm{m}$），偏航受阻尼饱和；25 s 窗口下 C++ 与 NumPy 双实现均为 0.0452 m / 313.7°/s |
| 悬停 $t=10\mathrm{s}$ 断 4 号桨（40 s，基线对照） | 原仓库 Simha $\mathbb{S}^2$ + 真实 3 桨分配 | 0.0983 | 0.1112 | 344.5 | 9.5 | 否 | 同工况下新增 $\mathrm{SO}(3)$ 稳态 RMSE 降幅约 23%，且偏航饱和速率与最大倾角略低 |
| 低推重比悬停断 4 号桨（$2T_{\max}=8.6\mathrm{N}<mg$） | **新增 $\mathrm{SO}(3)$** 保姿态缓降 + 真实 3 桨分配 | 0.8951（受控下落） | — | 26.7 | **0.1** | **否（软着陆）** | 对应论文真机 Figs. 21b–23b（Parrot Rolling Spider）：推力不足以悬停，放弃高度而保持水平姿态于 1.27 s 平稳着陆 |
| 140° 倒飞恢复 + 8 字轨迹（无扰 / 正弦扰） | **新增 $\mathrm{SO}(3)$**（同原仓库 Wrench 基准） | 0.8969 / 0.8666 | **0.0873 / 0.1148** | 325.4 / 321.8 | 46.3 / 46.4 | **否** | 对应论文仿真 Figs. 4–7 & 10–13；与原仓库 Simha $\mathbb{S}^2$（稳态 0.0799 / 0.1198 m）精度基本持平 |
| 正常姿态预旋 8 字轨迹（$\Omega_3(0)=10\mathrm{rad/s}$） | **新增 $\mathrm{SO}(3)$** + 真实 3 桨分配 $[0,20]\mathrm{N}$ | 0.1524 | **0.1495** | 573.0 | 41.4 | **否** | 印证论文 *Concluding remarks* 结论：真实单向正推力下需足够偏航角动量才能执行激进 8 字轨迹 |
| 140° 倒飞零初速（$\Omega_3(0)=0$） | $\mathrm{SO}(3)$ / 原 $\mathbb{S}^2$ + 真实 3 桨分配 | 89.8 / 77.3 | 108.2 / 89.4 | 526 / 870 | — | **是** | 暴露物理边界：零初速下 $T_2=\frac{M_2-M_1}{2d}\ge0$ 半平面约束使两类控制器在无起旋阶段时均无法制动翻滚 |

> **分清论文仿真与真机的核心差异**：论文**仿真**（$m=1\mathrm{kg},T_{\max}=20\mathrm{N}$，对角两桨最大升力 $40\mathrm{N}\gg{mg}$）在 4 号桨失效后可**保位置、保高度并跟踪 8 字轨迹**；论文**真机**（Parrot Rolling Spider，Figs. 20–23）因三桨总推力不足以克服重力，无法维持高度，实验目标明确界定为**仅保横滚/俯仰姿态不翻滚并受控缓降软着陆**，而非真机定点悬停。

![悬停4号电机失效与低推重比缓降对比](../figures/fig_so3_hover_comparison.png)

---

## 5. 与论文差异及未验证项

- **与论文核心差异**：
  1. **姿态误差构型**：论文采用球面平方根势能 $\Psi(q,q_d)=2-\sqrt{2(1+q_d^Tq)}$（在 $\theta\to180^\circ$ 梯度不消失）；本次补齐的 $\mathrm{SO}(3)$ 控制器采用标准 Lee 式矩阵误差 $e_R=\frac{1}{2}(R_d^TR-R^TR_d)^\vee$（$\|e_R\|=\sin(\theta)$），在常规悬停与小中倾角下响应更平顺，但在接近 $180^\circ$ 反跖点时恢复梯度略弱于论文 $\mathbb{S}^2$ 势能（故 140° 倒飞瞬态误差 0.897 m 略高于原 $\mathbb{S}^2$ 的 0.805 m）。
  2. **非对角惯量稳态偏置**：实际对象 $J$ 含非零惯性积 $J_{13}=0.0195,J_{23}=0.0317$，在 $\Omega_3\approx330^\circ/\mathrm{s}$ 高速自旋下产生 $\sim1\mathrm{N\cdot{m}}$ 离心力矩，使悬停存在 $\sim0.08\mathrm{m}$ 有界稳态偏置与 $\sim8^\circ$ 有界倾角（$\mathrm{SO}(3)$ 与原 $\mathbb{S}^2$ 均如此，已验证至 40 s 长期不发散）。
  3. **未公开参数辨识**：论文正文未给出具体 $C_d$ 数值与真机 PID/低通滤波参数，沿用仓库已验证的 $C_d=0.008$（使悬停偏航转速落在 $\sim300\text{--}330^\circ/\mathrm{s}$ 区间）。
- **未验证项（后续推进清单）**：
  1. **离散飞控频率 + 电机一阶滞后 + 故障检测延迟 + IMU/位置噪声联合鲁棒性**（如 250 Hz、$\tau_m=15\mathrm{ms}$、故障识别延迟 50–100 ms 下的 $\mathrm{SO}(3)$ 稳定边界）。
  2. **在线故障检测与隔离（FDI）模块**：当前仿真正如论文假设，已知 4 号电机在 $t=10\mathrm{s}$ 失效并瞬间切换分配矩阵，尚未接入无先验的在线断桨检测器。
  3. **真实物理平台（如 PX4/Crazyflie）在环与实飞验证**，以及针对非对角惯量 $J_{13},J_{23}$ 的自适应/积分扰动观测器补偿（以进一步消除高速自旋下的 0.08 m 悬停稳态偏移）。
  4. **零初速倒飞的“先起旋再改出”两阶段策略**：验证论文 *Concluding remarks* 提到的偏航起旋阶段在严格物理正推力 $[0,20]\mathrm{N}$ 下的倒飞改出可行性。
