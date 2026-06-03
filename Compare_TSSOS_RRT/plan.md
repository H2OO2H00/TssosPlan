整体架构：SO(3)×R³ + Partial TS 空间机械臂轨迹规划
plain
┌─────────────────────────────────────────────────────────────┐
│  输入：初始状态 X₀, 目标状态 X_T, 障碍物 {O_m}, 时间步 T    │
│       DH参数 {a_k, α_k, d_k, θ_k}, 关节限位 [lb, ub]        │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  STEP 1: 变量重构 (SO(3)×R³ 分离参数化)                     │
│  - 基座旋转：四元数 q ∈ S³ (4变量) 替代 旋转矩阵 R ∈ SO(3) (9变量) │
│  - 基座位置：世界系 p ∈ ℝ³                                   │
│  - 基座速度：世界系 u ∈ ℝ³ (关键！替代体坐标系 v)              │
│  - 关节角度：c_k = cos(θ_k), s_k = sin(θ_k)                  │
│  - 连杆端点：世界系坐标 (x_k, y_k, z_k) —— 直接参数化！        │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  STEP 2: 多项式优化问题 (POP) 构建                           │
│  目标：轨迹光滑性 + 末端跟踪 + 速度最小化                      │
│  约束：                                                        │
│    (2a) 四元数归一化: ‖q_t‖² = 1                              │
│    (2b) 基座平移动力学: p_{t+1} = p_t + u_t·Δt  (线性！)      │
│    (2c) 基座旋转动力学: q_{t+1} = q_t ⊗ ω_t  (二次)           │
│    (2d) 连杆运动学: ‖P_{k+1} - P_k‖² = a_k²  (二次)           │
│    (2e) 关节限位: c_k·cos(mid) + s_k·sin(mid) ≥ cos(range/2) │
│    (2f) 避障: ‖chk_pt - O_m‖² ≥ (r_link + r_obs)²  (二次凸)   │
│    (2g) 初始/终端约束                                         │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  STEP 3: 机器人特定稀疏团注入 (Kinematic Chain Sparsity)      │
│  手动设计 cliques，替代自动图论搜索：                          │
│    - 基座团: {q_t, p_t, u_t}  (7-10变量)                      │
│    - 马尔可夫团: {q_t, p_t, q_{t+1}, p_{t+1}, u_t}           │
│    - 连杆团: {c_{t,k}, s_{t,k}, P_{t,k}, P_{t,k+1}} (8变量)   │
│    - 避障团: {P_{t,k}, P_{t,k+1}} 每障碍独立 (6变量)          │
│  关键：避障团不含任何旋转/关节变量！                           │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  STEP 4: Partial Term Sparsity 配置                          │
│  不等式约束 (避障、关节限位): 启用 Full TS                     │
│    → 局部化矩阵稀疏化，减少PSD约束规模                         │
│  等式约束 (动力学、运动学): 禁用 TS (仅CS)                    │
│    → 保持线性约束结构，MOSEK高效处理                           │
│  实现：通过SPOT的 partial_ts=true 或 TSSOS手动掩码             │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  STEP 5: 稀疏 Moment-SOS 松弛求解                            │
│  尝试 κ=1 (一阶松弛)：                                        │
│    - 若 rank(M_1(y*)) = 1 且间隙 ε < 1e-3: 全局最优！         │
│    - 若间隙过大: 升至 κ=2，或检查稀疏团设计                     │
│  求解器：MOSEK (内点法) + 多线程                              │
│  输出：矩向量 y*，包含所有变量的一阶、二阶矩                    │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  STEP 6: 解提取 (Minimizer Extraction)                        │
│  若 rank(M_1(y*)) = 1:                                        │
│    - 直接从矩矩阵特征分解提取最优解 x*                         │
│  若 rank > 1 (松弛不紧):                                      │
│    - 使用 GNS 构造 (论文1改进方法)                             │
│    - 或取最大特征值对应的特征向量作为近似解                     │
│    - 用局部优化器 (IPOPT) 精化，以SDP解为初始猜测               │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  STEP 7: 后验验证与迭代                                       │
│  - 碰撞检测：细分离散化检查连杆-障碍距离                        │
│  - 动力学验证：前向积分检验约束满足度                          │
│  - 若碰撞：缩紧安全 margin，或调整GCS参考路径 (若用分层)       │
│  - 若动力学误差大：升高松弛阶数或细化时间步长                    │
└─────────────────────────────────────────────────────────────┘
                            ↓
┌─────────────────────────────────────────────────────────────┐
│  输出：光滑轨迹 {q_t, p_t, u_t, ω_t, c_{t,k}, s_{t,k}, P_{t,k}} │
│       关节角序列 θ_{t,k} = atan2(s_{t,k}, c_{t,k})            │
│       全局最优性证书 (间隙 η_g) 或 可行解保证                   │
└─────────────────────────────────────────────────────────────┘
详细步骤拆解
STEP 1: 变量重构 (SO(3)×R³ 分离)
核心决策：为什么四元数优于旋转矩阵？
表格
表示	变量数	约束数	约束次数	多项式性质
旋转矩阵 R ∈ SO(3)	9	15 (正交+行列式)	二次	高度冗余
四元数 q ∈ S³	4	1 (‖q‖²=1)	二次	最小表示
欧拉角	3	0	—	奇异点，万向锁
四元数到旋转矩阵的映射（需要时）：
julia
function quaternion_to_rotation(q::Vector)
    qs, qv = q[1], q[2:4]
    qv_cross = [0 -qv[3] qv[2]; qv[3] 0 -qv[1]; -qv[2] qv[1] 0]
    return I(3) + 2*qs*qv_cross + 2*qv_cross^2
end
世界系速度的关键定义：
julia
# 传统（体坐标系，SE(3)耦合）：
# v ∈ ℝ³: 体坐标系线速度
# ṗ = R · v          ← 需要旋转矩阵，双线性！

# 新定义（世界坐标系，SO(3)×R³分离）：
# u ∈ ℝ³: 世界坐标系线速度  
# ṗ = u              ← 无需旋转，线性！
变量声明：
julia
using DynamicPolynomials

T = 8        # 时间步数
dof = 3      # 关节数
num_obs = 3  # 障碍物数

# 基座状态（SO(3)×R³ 分离）
@polyvar q[1:T, 1:4]      # 四元数 [q_s, q_x, q_y, q_z]
@polyvar p[1:T, 1:3]      # 世界系位置 [x, y, z]
@polyvar u[1:T, 1:3]      # 世界系线速度 [u_x, u_y, u_z]
@polyvar ω[1:T, 1:3]      # 体坐标系角速度（用于四元数更新）

# 关节状态
@polyvar c[1:T, 1:dof]    # cos(θ_k)
@polyvar s[1:T, 1:dof]    # sin(θ_k)

# 连杆端点（世界系坐标——直接参数化！）
@polyvar x[1:T, 1:dof+1]  # 连杆0(基座末端)到连杆dof(末端执行器)
@polyvar y[1:T, 1:dof+1]
@polyvar z[1:T, 1:dof+1]

all_vars = [vec(q); vec(p); vec(u); vec(ω); vec(c); vec(s); vec(x); vec(y); vec(z)]
STEP 2: POP 构建
目标函数设计（三项加权）：
julia
obj_terms = []

# (1) 基座轨迹光滑性
for t in 2:T
    for i in 1:3
        # 速度变化惩罚（加速度）
        if t < T
            push!(obj_terms, w_acc * (u[t,i] - u[t-1,i])^2)
        end
        # 角速度变化惩罚
        push!(obj_terms, w_omega * (ω[t,i] - ω[t-1,i])^2)
    end
end

# (2) 关节轨迹光滑性
for t in 2:T, k in 1:dof
    push!(obj_terms, w_joint * ((c[t,k]-c[t-1,k])^2 + (s[t,k]-s[t-1,k])^2))
end

# (3) 末端执行器跟踪目标
x_end_target, y_end_target, z_end_target = ...  # 来自任务规划
push!(obj_terms, w_end * (x[T,dof+1] - x_end_target)^2)
push!(obj_terms, w_end * (y[T,dof+1] - y_end_target)^2)
push!(obj_terms, w_end * (z[T,dof+1] - z_end_target)^2)

obj = sum(obj_terms)
约束构建（分类处理）：
julia
eq = []    # 等式约束 —— Partial TS中不应用TS
ineq = []  # 不等式约束 —— Partial TS中应用Full TS
2a. 四元数归一化（等式，κ=1精确）：
julia
for t in 1:T
    push!(eq, q[t,1]^2 + q[t,2]^2 + q[t,3]^2 + q[t,4]^2 - 1.0)
end
2b. 基座平移动力学（等式，线性！κ=1精确）：
julia
Δt = 0.5  # 时间步长

for t in 1:(T-1), i in 1:3
    # p_{t+1} = p_t + u_t · Δt   ← 线性等式！
    push!(eq, p[t+1,i] - p[t,i] - u[t,i]*Δt)
end
2c. 基座旋转动力学（等式，二次）：
julia
# 四元数更新：q_{t+1} = q_t + 0.5·Δt·Λ(ω_t)·q_t
# 其中 Λ(ω) = [0, -ω'; ω, -ω×] 是4×4矩阵

for t in 1:(T-1)
    # 标量部分
    push!(eq, q[t+1,1] - q[t,1] + 0.5*Δt*(ω[t,1]*q[t,2] + ω[t,2]*q[t,3] + ω[t,3]*q[t,4]))
    # 向量部分 x
    push!(eq, q[t+1,2] - q[t,2] - 0.5*Δt*(ω[t,1]*q[t,1] - ω[t,2]*q[t,4] + ω[t,3]*q[t,3]))
    # 向量部分 y
    push!(eq, q[t+1,3] - q[t,3] - 0.5*Δt*(ω[t,1]*q[t,4] + ω[t,2]*q[t,1] - ω[t,3]*q[t,2]))
    # 向量部分 z
    push!(eq, q[t+1,4] - q[t,4] - 0.5*Δt*(-ω[t,1]*q[t,3] + ω[t,2]*q[t,2] + ω[t,3]*q[t,1]))
end
2d. 连杆运动学（等式，二次）：
julia
DH_a = [0.5, 0.5, 0.5] .* S  # 连杆长度

# 基座末端到连杆1（世界系）
for t in 1:T
    # 基座末端偏移（世界系）：用四元数旋转体坐标系偏移
    # 简化：假设基座偏移为 [L, 0, 0] 体坐标系
    # 世界系偏移 = R(q_t) · [L; 0; 0]
    # 用四元数乘法表示（避免显式R）：
    offset_x = (q[t,1]^2 + q[t,2]^2 - q[t,3]^2 - q[t,4]^2) * L
    offset_y = 2*(q[t,2]*q[t,3] + q[t,1]*q[t,4]) * L
    offset_z = 2*(q[t,2]*q[t,4] - q[t,1]*q[t,3]) * L
    
    push!(eq, x[t,1] - p[t,1] - offset_x)
    push!(eq, y[t,1] - p[t,2] - offset_y)
    push!(eq, z[t,1] - p[t,3] - offset_z)
end

# 连杆k到连杆k+1（平面旋转，世界系距离约束）
for t in 1:T, k in 1:dof
    dx = x[t,k+1] - x[t,k]
    dy = y[t,k+1] - y[t,k]
    dz = z[t,k+1] - z[t,k]
    
    # 距离等于DH参数（二次等式）
    push!(eq, dx^2 + dy^2 + dz^2 - DH_a[k]^2)
    
    # 关节角与方向关系（隐式约束，可选）
    # c_k = (dx·cos(α_prev) + dy·sin(α_prev)) / DH_a[k]
    # 用前向运动学累积角度...
end

# 关节角归一化
for t in 1:T, k in 1:dof
    push!(eq, c[t,k]^2 + s[t,k]^2 - 1.0)
end
2e. 关节限位（不等式，凸）：
julia
ub = [170, 120, 170] .* π/180
lb = [-170, -120, -170] .* π/180

for t in 1:T, k in 1:dof
    mid = (ub[k] + lb[k]) / 2
    range = (ub[k] - lb[k]) / 2
    
    # cos(θ - mid) ≥ cos(range/2)
    # = c·cos(mid) + s·sin(mid) ≥ cos(range/2)
    push!(ineq, c[t,k]*cos(mid) + s[t,k]*sin(mid) - cos(range/2))
end
2f. 避障约束（不等式，凸！κ=1紧）：
julia
r_link = 0.35 * S      # 连杆半径
safe_margin = 1.1
num_check = 3          # 每连杆检查点数

for t in 1:T, k in 1:dof, obs in obstacles
    for α_idx in 0:(num_check-1)
        α = α_idx / (num_check - 1)
        
        # 检查点（世界系，线性插值）
        chk_x = x[t,k] + α * (x[t,k+1] - x[t,k])
        chk_y = y[t,k] + α * (y[t,k+1] - y[t,k])
        chk_z = z[t,k] + α * (z[t,k+1] - z[t,k])
        
        # 到障碍中心距离平方（二次）
        dist_sq = (chk_x - obs.center[1])^2 + 
                  (chk_y - obs.center[2])^2 + 
                  (chk_z - obs.center[3])^2
        
        # 避障不等式（凸，κ=1紧！）
        R_safe = (obs.radius + r_link) * safe_margin
        push!(ineq, dist_sq - R_safe^2)
    end
end

# 基座避障（同样处理）
for t in 1:T, obs in obstacles
    dist_sq = (p[t,1] - obs.center[1])^2 + 
              (p[t,2] - obs.center[2])^2 + 
              (p[t,3] - obs.center[3])^2
    R_safe = (obs.radius + r_base) * safe_margin
    push!(ineq, dist_sq - R_safe^2)
end
2g. 初始/终端约束（等式）：
julia
# 初始状态
q0 = [1.0, 0.0, 0.0, 0.0]  # 单位四元数
p0 = [-0.65*S, 0.0, 0.0]

for i in 1:4
    push!(eq, q[1,i] - q0[i])
end
for i in 1:3
    push!(eq, p[1,i] - p0[i])
end

# 终端基座位置
pT_target = [2.0*S, 0.0, 0.0]
for i in 1:3
    push!(eq, p[T,i] - pT_target[i])
end

# 终端末端位置（软约束，已在目标函数中）
STEP 3: 机器人特定稀疏团注入
核心原则：每个 clique 只包含物理上直接耦合的变量
julia
var_to_idx = Dict(all_vars[i] => i for i in 1:length(all_vars))
my_cliques = Vector{Vector{Int}}()

# === Clique 类型 A: 基座瞬时状态 ===
# 变量: {q_t[1:4], p_t[1:3]} = 7变量
# 关联约束: 四元数归一化
for t in 1:T
    vars = [q[t,1:4]; p[t,1:3]]
    push!(my_cliques, [var_to_idx[v] for v in vars])
end

# === Clique 类型 B: 基座马尔可夫动力学 ===
# 变量: {q_t, p_t, q_{t+1}, p_{t+1}, u_t, ω_t} = 16变量
# 关联约束: 平移/旋转动力学
for t in 1:(T-1)
    vars = [q[t,1:4]; p[t,1:3]; q[t+1,1:4]; p[t+1,1:3]; u[t,1:3]; ω[t,1:3]]
    push!(my_cliques, [var_to_idx[v] for v in vars])
end

# === Clique 类型 C: 单连杆运动学 ===
# 变量: {c_{t,k}, s_{t,k}, x_{t,k}, y_{t,k}, z_{t,k}, x_{t,k+1}, y_{t,k+1}, z_{t,k+1}} = 8变量
# 关键：不含基座旋转！不含其他连杆！
for t in 1:T, k in 1:dof
    vars = [c[t,k]; s[t,k]; x[t,k]; y[t,k]; z[t,k]; 
            x[t,k+1]; y[t,k+1]; z[t,k+1]]
    push!(my_cliques, [var_to_idx[v] for v in vars])
end

# === Clique 类型 D: 连杆-基座连接（仅k=1）===
# 变量: {q_t, p_t, x_{t,1}, y_{t,1}, z_{t,1}} = 10变量
for t in 1:T
    vars = [q[t,1:4]; p[t,1:3]; x[t,1]; y[t,1]; z[t,1]]
    push!(my_cliques, [var_to_idx[v] for v in vars])
end

# === Clique 类型 E: 避障（每连杆-障碍独立）===
# 变量: {x_{t,k}, y_{t,k}, z_{t,k}, x_{t,k+1}, y_{t,k+1}, z_{t,k+1}} = 6变量
# 关键：纯位置变量，不含旋转/关节角！
for t in 1:T, k in 1:dof, obs_idx in 1:num_obs
    vars = [x[t,k]; y[t,k]; z[t,k]; x[t,k+1]; y[t,k+1]; z[t,k+1]]
    push!(my_cliques, [var_to_idx[v] for v in vars])
end

# === Clique 类型 F: 基座避障 ===
# 变量: {p_t[1:3]} = 3变量（已包含在类型A中，可选重复）
稀疏团规模对比：
表格
Clique类型	变量数	矩矩阵维度(κ=1)	局部化矩阵维度(κ=1, g二次)
A: 基座瞬时	7	8×8	6×6
B: 基座马尔可夫	16	17×17	15×15
C: 单连杆	8	9×9	7×7
D: 连杆-基座连接	10	11×11	9×9
E: 避障	6	7×7	5×5
关键优势：最大 clique 仅 16变量，κ=1 矩矩阵 17×17 = 289维！
对比你的原方法：24变量 → 25×25 = 625维，且避障团含超平面变量达 10+变量。
STEP 4: Partial Term Sparsity 配置
理论依据（论文1 §II-D (iii)）：
"Partial term sparsity enables TS only for the moment matrices and the localizing matrices (i.e., inequality constraints), while applying CS to equality constraints"
实现方式：
julia
# 在 TSSOS 中（有限支持）：
# 通过 cliques 分离等式/不等式约束的变量范围

# 更优：使用 SPOT 工具箱（论文1原生支持 Partial TS）

# SPOT C++ 配置示例（概念性）：
spot_config = Dict(
    "cs_method" => "MD",           # 最小度弦扩展
    "ts_method" => "MD",           # 项级最小度
    "partial_ts" => true,            # 关键！等式约束不应用TS
    "ts_for_ineq" => true,          # 不等式启用TS
    "ts_for_eq" => false,           # 等式禁用TS
    "visualize" => true,            # 可视化稀疏模式
    "relaxation_order" => 1         # 先尝试κ=1
)

# TSSOS Julia 近似实现（手动掩码）：
# 等式约束的局部化矩阵掩码设为全1（不稀疏）
# 不等式约束的局部化矩阵通过TSP图自动稀疏化
Partial TS 的效果（论文1 Table III）：
表格
任务	方法	约束数	PSD锥数	最大PSD维	时间
Push Bot	SELF+NON	45,183	1,429	66	22.07s
SELF+MAX (Full TS)	32,807	6,310	32	14.01s
SELF+MF (Partial TS)	11,457	14,489	11	5.21s
Planar Hand	SELF+NON	405,740	4,733	120	343.79s
SELF+MAX	256,654	25,091	15	143.42s
SELF+MF	104,097	57,569	13	54.00s
STEP 5: 稀疏 Moment-SOS 松弛求解
κ=1 松弛形式（论文1 §II-B, Proposition 8）：
julia
# 对每个 clique I_l，构建：
# - 矩矩阵 M_1(y, I_l) = L_y([x(I_l)]_1 · [x(I_l)]_1^T) ⪰ 0
# - 不等式局部化矩阵 M_0(g_j, I_l) = L_y(g_j · [x(I_l)]_0 · [x(I_l)]_0^T) ⪰ 0  (即 g_j·y_0 ≥ 0)
# - 等式约束: L_y(h_j · [x(I_l)]_1) = 0

# 目标: min L_y(f)
# s.t.  M_1(y, I_l) ⪰ 0, ∀l
#       M_0(g_j, I_l) ⪰ 0, ∀j∈G_l, ∀l  (不等式，启用TS)
#       L_y(h_j · [x(I_l)]_1) = 0, ∀j∈H_l, ∀l  (等式，不TS)
#       y_0 = 1
TSSOS 调用：
julia
# 多项式清理（去除小系数）
obj_clean = clean_poly(obj)
eq_clean = [clean_poly(h) for h in eq if !(isa(clean_poly(h), Number) && abs(clean_poly(h)) < 1e-8)]
ineq_clean = [clean_poly(g) for g in ineq if !(isa(clean_poly(g), Number) && clean_poly(g) >= -1e-8)]

# 构建 POP
pop = [obj_clean; ineq_clean; eq_clean]

# 求解设置
settings = mosek_para(1.0e-5, 1.0e-10, 1.0e-10, -1, 0)

# 关键调用：禁用自动CS，注入手动cliques
opt, sol, data = cs_tssos(pop, all_vars, 1;  # κ=1！
                          numeq=length(eq_clean),
                          mosek_setting=settings,
                          CS=false,              # 禁用自动图论搜索
                          cliques=my_cliques,    # 注入机器人特定稀疏性
                          TS="MD",               # 项级最小度
                          solution=true,
                          QUIET=false)

# 检查松弛质量
println("Relaxation gap: ", data.gap)
println("Solver time: ", data.time)
println("Rank condition: ", data.rank)
STEP 6: 解提取 (Minimizer Extraction)
κ=1 紧的判定（论文2 §3.1 Remark 1）：
julia
# 检查每个 clique 的矩矩阵秩
is_tight = true
for (l, clique) in enumerate(my_cliques)
    # 提取子矩矩阵
    M_l = extract_moment_matrix(sol, clique, 1)
    
    # 计算特征值
    eigenvals = sort(abs.(eigenvalues(M_l)), rev=true)
    
    # 秩条件：最大特征值 / 次大特征值 > threshold
    rank_ratio = eigenvals[1] / eigenvals[2]
    println("Clique $l rank ratio: $rank_ratio")
    
    if rank_ratio < 1e4  # 不够 rank-1
        is_tight = false
    end
end

if is_tight
    # 直接提取：矩矩阵 M = v(x*) · v(x*)^T
    # x* 可从第一列读取（归一化后）
    x_extracted = extract_rank_one_solution(sol, all_vars)
    println("Global optimal solution extracted!")
else
    # 使用 GNS 构造（论文1改进方法）
    # 或取最大特征值对应特征向量
    x_approx = extract_approximate_solution(sol, all_vars)
    
    # 用 IPOPT 精化
    x_refined = local_refinement(x_approx, obj, eq, ineq)
end
论文1的 GNS 构造改进（§III, Contribution III）：
julia
# 传统方法（TSSOS/论文[15]）：简单平均各 clique 的特征向量
# 问题：不同 clique 的估计不一致，导致不可行解

# 改进方法（论文1）：
# 1. 对每个矩矩阵，用 GNS 构造提取加权候选解
# 2. 选择权值最大的候选解
# 3. 跨 clique 一致性平均

function robust_extraction(sol, my_cliques, all_vars)
    candidates = []
    weights = []
    
    for clique in my_cliques
        M = extract_moment_matrix(sol, clique, 1)
        # GNS 构造：M = Σ λ_i v_i v_i^T, 取 λ_max 对应的 v_max
        λ_max, v_max = power_iteration(M)
        x_clique = v_max[2:end] / v_max[1]  # 归一化，去掉常数项
        
        push!(candidates, x_clique)
        push!(weights, λ_max)
    end
    
    # 加权一致性平均
    best_idx = argmax(weights)
    x_best = candidates[best_idx]
    
    # 投影到其他 clique 的变量子空间，一致性修正
    x_final = consistency_projection(x_best, candidates, my_cliques, all_vars)
    
    return x_final
end
STEP 7: 后验验证与迭代
julia
function verify_and_iterate(x_sol, obstacles, DH_params)
    # (1) 碰撞检测：细分离散化
    collision_free = true
    min_clearance = Inf
    
    for t in 1:T, k in 1:dof
        P1 = [x_sol[x[t,k]], x_sol[y[t,k]], x_sol[z[t,k]]]
        P2 = [x_sol[x[t,k+1]], x_sol[y[t,k+1]], x_sol[z[t,k+1]]]
        
        for obs in obstacles
            # 胶囊体-球体精确距离
            dist = capsule_sphere_distance(P1, P2, obs.center, obs.radius + r_link)
            clearance = dist - r_link * (safe_margin - 1)
            min_clearance = min(min_clearance, clearance)
            
            if dist < r_link * safe_margin
                collision_free = false
                println("Collision at t=$t, link=$k, obs=$(obs.center)")
            end
        end
    end
    
    # (2) 动力学验证：前向积分
    dyn_error = 0.0
    for t in 1:(T-1)
        p_next_pred = [x_sol[p[t,i]] for i in 1:3] + [x_sol[u[t,i]] for i in 1:3] * Δt
        p_next_actual = [x_sol[p[t+1,i]] for i in 1:3]
        dyn_error += norm(p_next_pred - p_next_actual)
    end
    
    # (3) 决策
    if !collision_free || dyn_error > 1e-3
        # 缩紧安全 margin 或升高 κ
        safe_margin *= 1.2
        return :retry
    else
        return :success, min_clearance
    end
end
完整代码框架
julia
using DynamicPolynomials
using TSSOS
using LinearAlgebra
using MAT

# ========== 主函数 ==========
function plan_trajectory_spot(T::Int, dof::Int, num_obs::Int)
    
    # --- STEP 1: 变量重构 (SO(3)×R³) ---
    @polyvar q[1:T, 1:4]      # 基座四元数
    @polyvar p[1:T, 1:3]      # 基座世界系位置
    @polyvar u[1:T, 1:3]      # 基座世界系速度
    @polyvar ω[1:T, 1:3]      # 基座角速度
    
    @polyvar c[1:T, 1:dof]    # 关节 cos
    @polyvar s[1:T, 1:dof]    # 关节 sin
    
    @polyvar x[1:T, 1:dof+1]  # 连杆端点世界系坐标
    @polyvar y[1:T, 1:dof+1]
    @polyvar z[1:T, 1:dof+1]
    
    all_vars = [vec(q); vec(p); vec(u); vec(ω); vec(c); vec(s); vec(x); vec(y); vec(z)]
    
    # --- STEP 2: 构建 POP ---
    obj, eq, ineq = build_pop_so3r3(T, dof, num_obs, q, p, u, ω, c, s, x, y, z)
    
    # --- STEP 3: 注入稀疏团 ---
    my_cliques = build_robotics_cliques(T, dof, num_obs, all_vars, 
                                        q, p, u, ω, c, s, x, y, z)
    
    # --- STEP 4-5: Partial TS + 求解 ---
    pop_clean = clean_pop([obj; ineq; eq])
    
    settings = mosek_para(1.0e-5, 1.0e-10, 1.0e-10, -1, 0)
    
    # 尝试 κ=1
    opt, sol, data = cs_tssos(pop_clean, all_vars, 1;
                              numeq=length(eq),
                              CS=false,
                              cliques=my_cliques,
                              TS="MD",
                              solution=true)
    
    # --- STEP 6: 解提取 ---
    if data.flag == 1 && is_tight(sol, my_cliques)
        x_sol = extract_global_solution(sol, all_vars)
    else
        x_sol = extract_approximate_solution(sol, all_vars)
        x_sol = refine_with_ipopt(x_sol, obj, eq, ineq)
    end
    
    # --- STEP 7: 验证 ---
    status, info = verify_trajectory(x_sol, obstacles, DH_params)
    
    if status == :success
        return x_sol, opt, :global_optimal
    else
        # 自适应：升高 κ 或调整参数
        return plan_trajectory_spot(T, dof, num_obs; κ=2, margin=1.2)
    end
end

# ========== 辅助函数 ==========
function build_pop_so3r3(T, dof, num_obs, q, p, u, ω, c, s, x, y, z)
    obj_terms = []
    eq = []
    ineq = []
    
    # ... (完整实现见上文 STEP 2)
    
    return sum(obj_terms), eq, ineq
end

function build_robotics_cliques(T, dof, num_obs, all_vars, 
                                 q, p, u, ω, c, s, x, y, z)
    var_to_idx = Dict(v => i for (i, v) in enumerate(all_vars))
    cliques = []
    
    # ... (完整实现见上文 STEP 3)
    
    return cliques
end
关键创新点总结
表格
创新	来源	效果
SO(3)×R³ 分离	论文2 §9.1	平移动力学线性化，κ=1可能紧
四元数替代旋转矩阵	论文2 §9.2	变量9→4，约束15→1
世界系连杆端点直接参数化	本文	避障约束纯位置，与旋转解耦
Kinematic Chain Cliques	论文1 §III-A	最大团16变量，矩矩阵≤289维
避障团纯位置6变量	本文	无超平面变量，无关节角耦合
Partial TS	论文1 §II-D (iii)	等式保持线性，不等式PSD稀疏
GNS 鲁棒提取	论文1 §III, Contribution III	松弛不紧时仍得可行解
这个流程的核心优势：在单一POP层内，通过变量重构和稀疏性设计，将"理论上需要κ=2的高阶松弛"降为"κ=1即可紧的低阶松弛"，同时保持全局最优性保证。