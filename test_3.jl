using DynamicPolynomials
using TSSOS
using LinearAlgebra
using MAT
using Printf

# =========================================================================
# TSSOS Skeleton Planner (Base + Elbow + EndEffector)
# =========================================================================

function solve_skeleton_planning()
    println("="^60)
    println("Step 1: Setting up Skeleton Optimization...")

    # 1. 物理参数定义
    d = 3                # 多项式阶数 (Cubic)
    N_checks = 20        # 时间采样密度
    
    # 机械臂连杆长度 (双连杆模型)
    L1 = 1.0
    L2 = 1.0
    
    # 刚体长度松弛因子 (给求解器一点 "弹性" 空间，否则无解)
    len_tol = 0.05 
    L1_min_sq = (L1 - len_tol)^2
    L1_max_sq = (L1 + len_tol)^2
    L2_min_sq = (L2 - len_tol)^2
    L2_max_sq = (L2 + len_tol)^2

    # 障碍物 (中心位置阻挡中间连杆)
    obs_center = [1.0, 0.5, 0.5] 
    obs_radius = 0.25
    link_radius = 0.1
    safe_dist_sq = (obs_radius + link_radius + 0.05)^2 # 0.05是额外安全余量

    # 边界状态 (Start & Goal)
    # Start: 伸直状态，在原点
    start_pose = (
        base  = [0.0, 0.0, 0.0],
        elbow = [1.0, 0.0, 0.0],
        ee    = [2.0, 0.0, 0.0]
    )
    # Goal: 弯曲状态，且基座移动了，绕过障碍物
    goal_pose = (
        base  = [1.0, 0.0, 0.0], 
        elbow = [1.5, 0.8, 0.5], # 抬高肘部避障
        ee    = [2.0, 1.0, 0.0]
    )

    # 2. 定义优化变量 (3个关键点的多项式系数)
    @polyvar Cb[1:3, 1:d+1]   # Base Position Coefficients
    @polyvar Cel[1:3, 1:d+1]  # Elbow Position Coefficients
    @polyvar Ce[1:3, 1:d+1]   # EE Position Coefficients
    
    all_vars = [vec(Cb); vec(Cel); vec(Ce)]

    # 3. 构建约束容器
    ineq_cons = Vector{Any}()
    eq_cons   = Vector{Any}()

    # --- A. 边界约束 (t=0 和 t=1) ---
    for i in 1:3
        # Start (t=0)
        push!(eq_cons, Cb[i,1]  - start_pose.base[i])
        push!(eq_cons, Cel[i,1] - start_pose.elbow[i])
        push!(eq_cons, Ce[i,1]  - start_pose.ee[i])
        
        # Goal (t=1)
        pb_end  = sum(Cb[i,k]  for k in 1:d+1)
        pel_end = sum(Cel[i,k] for k in 1:d+1)
        pe_end  = sum(Ce[i,k]  for k in 1:d+1)
        
        push!(eq_cons, pb_end  - goal_pose.base[i])
        push!(eq_cons, pel_end - goal_pose.elbow[i])
        push!(eq_cons, pe_end  - goal_pose.ee[i])
    end

    # --- B. 骨架几何约束 & 全身避障 (Dense Sampling) ---
    time_steps = range(0, 1, length=N_checks)
    
    for t_val in time_steps
        t = Float64(t_val)
        
        # 1. 构造当前时刻的位置表达式
        Pb  = [sum(Cb[i,k]  * t^(k-1) for k in 1:d+1) for i in 1:3]
        Pel = [sum(Cel[i,k] * t^(k-1) for k in 1:d+1) for i in 1:3]
        Pe  = [sum(Ce[i,k]  * t^(k-1) for k in 1:d+1) for i in 1:3]
        
        # 2. 连杆长度约束 (Link Length Constraints)
        # Link 1: ||Pel - Pb|| ≈ L1
        d_sq_L1 = sum((Pel[i] - Pb[i])^2 for i in 1:3)
        push!(ineq_cons, L1_max_sq - d_sq_L1)
        push!(ineq_cons, d_sq_L1 - L1_min_sq)
        
        # Link 2: ||Pe - Pel|| ≈ L2
        d_sq_L2 = sum((Pe[i] - Pel[i])^2 for i in 1:3)
        push!(ineq_cons, L2_max_sq - d_sq_L2)
        push!(ineq_cons, d_sq_L2 - L2_min_sq)
        
        # 3. 全身避障约束 (Whole-Body Collision Avoidance)
        # 检查关键点 + 连杆中点
        P_mid1 = [(Pb[i] + Pel[i])/2.0 for i in 1:3]
        P_mid2 = [(Pel[i] + Pe[i])/2.0 for i in 1:3]
        
        points_to_check = [Pb, Pel, Pe, P_mid1, P_mid2]
        
        for pt in points_to_check
            dist_sq = sum((pt[i] - obs_center[i])^2 for i in 1:3)
            push!(ineq_cons, dist_sq - safe_dist_sq)
        end
    end

    # --- C. 目标函数 (平滑度 + 能量) ---
    # 最小化系数平方和，使轨迹尽可能“直”且平滑
    obj = sum(Cb.^2) + sum(Cel.^2) + sum(Ce.^2)

    println("Step 2: Solving Optimization Problem...")
    println("Constraints: Eq=$(length(eq_cons)), Ineq=$(length(ineq_cons))")
    
    # --- D. 类型转换 (防止 StackOverflow 的关键步骤) ---
    pop_any = Vector{Any}()
    push!(pop_any, obj)
    append!(pop_any, ineq_cons)
    append!(pop_any, eq_cons)
    
    # 强转为 Polynomial 类型
    PolyType = typeof(obj + 1.0)
    pop_solver = Vector{PolyType}(undef, length(pop_any))
    for i in 1:length(pop_any); pop_solver[i] = pop_any[i]; end

    # --- E. 求解 ---
    # Order 1 (Quadratic Constraints) 足够
    opt, sol, data = cs_tssos_first(pop_solver, all_vars, 1; 
                                    numeq=length(eq_cons), TS="MD", solution=true)

    # --- F. 保存结果 ---
    if sol !== nothing
        println("\nSUCCESS! Skeleton Trajectory Optimized.")
        
        val_map = Dict(all_vars[i] => sol[i] for i in 1:length(all_vars))
        
        # 提取三个矩阵
        Cb_sol  = zeros(3, d+1)
        Cel_sol = zeros(3, d+1)
        Ce_sol  = zeros(3, d+1)
        
        for i in 1:3, k in 1:d+1
            Cb_sol[i, k]  = val_map[Cb[i, k]]
            Cel_sol[i, k] = val_map[Cel[i, k]]
            Ce_sol[i, k]  = val_map[Ce[i, k]]
        end
        
        # 保存
        matwrite("skeleton_traj.mat", Dict(
            "Cb" => Cb_sol,
            "Cel" => Cel_sol,
            "Ce" => Ce_sol
        ))
        println("Result saved to 'skeleton_traj.mat'")
    else
        println("Optimization FAILED. Status: $(data.flag)")
    end
end

solve_skeleton_planning()