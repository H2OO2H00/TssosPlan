# 空间机械臂规划：RRT / TrajOpt / TSSOS 三路对比

在**相同初始条件**下对比三种规划范式：

| 方法 | 类型 | 脚本 |
|------|------|------|
| **Bi-RRT** | 采样 | `run_rrt.m` |
| **TrajOpt (SCP)** | 局部序列凸优化 + QP | `run_trajopt.m` |
| **TSSOS** | 全局多项式/SOS 松弛 | `run_plan.jl` |

## 对齐场景 (`config_shared.m`)

| 项目 | 值 |
|------|-----|
| 障碍物 | (1,0,0,0.5), (1,0,-1.3,0.5), (3,-0.5,-0.5,0.5) |
| 起点 | 基座 [-0.65,0,0], RPY [0,π/2,0], 关节 [0,0,0] |
| 终点 | 基座 [2,0,0], RPY [0,0,0], 关节 [-0.5,0.5,1.0] |
| 路点数 N | 8（与 plan.jl Time 一致） |

## 目录结构

```
Compare_TSSOS_RRT/
  config_shared.m
  robot_fk_utils.m
  SpaceRobotPlanner3D_aligned.m
  run_rrt.m
  run_trajopt.m          % run_trajopt / run_trajopt('rrt')
  run_plan.jl
  compare_vis.m
  run_compare.m
  trajopt/
    trajopt_scp.m
    trajopt_build_qp.m
    trajopt_linearize_collision.m
    trajopt_init_guess.m
  results/
    rrt_result.mat
    trajopt_result.mat       % linear 初值
    trajopt_result_rrt.mat   % RRT 热启动（可选）
    tssos_result.mat
```

## 运行步骤

```matlab
cd Compare_TSSOS_RRT
run_compare          % RRT + TrajOpt；若已有 tssos 则自动 compare_vis
```

```bash
julia run_plan.jl    % TSSOS（需 Julia + TSSOS + Mosek）
```

```matlab
compare_vis          % 三路可视化与指标表
```

TrajOpt 可选 RRT 热启动：

```matlab
run_trajopt('rrt')
```

## TrajOpt 说明

- **SCP 流程**：离散路点 → 线性化球形避障 → `quadprog` 解 QP → 迭代至收敛
- **初值**：默认起终点线性插值（体现局部方法对初值敏感）；可选 RRT 热启动
- **可行性恢复**：前 5 轮不加碰撞约束，再逐步启用 SCP 避障
- **运动学**：rotZ 三连杆，与 `plan.jl` 一致
- **角动量**：本实验为运动学 TrajOpt（与 plan.jl 当前模型一致）；论文中的角动量项未纳入 QP

## 实测指标（示例）

| 指标 | RRT | TrajOpt (linear) | TSSOS |
|------|-----|------------------|-------|
| 规划时间 | ~3.5 s | ~3 s | ~107 s |
| 基座路径长度 | ~5.4 m | ~3–4 m | ~3.4 m |
| 末端路径长度 | ~19.8 m | ~6–8 m | ~6.3 m |
| 关节平滑度 | ~8.5e-3 | ~1e-2 | ~1.2e-6 |
| 碰撞复检 | 通过 | 视初值而定 | 见 plan.jl 标志 |

**论文叙述要点**：RRT 快但轨迹曲折；TrajOpt 依赖初值、易陷局部极小；TSSOS 耗时长但全局松弛下轨迹更平滑、路径更短。

## 输出图表 (`compare_vis`)

1. 基座 / 末端 3D 轨迹（含障碍物）
2. 关节加速度能量对比
3. 关节角曲线
4. 路径长度 / 平滑度 / 规划时间柱状图
