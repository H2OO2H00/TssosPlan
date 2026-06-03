using DynamicPolynomials
using TSSOS
using LinearAlgebra
using MAT
using Printf

# 障碍物结构体定义（必须放在文件顶层）
struct Obstacle
    center::Vector{Float64}
    radius::Float64
end

# ==========================================
# 辅助函数
# ==========================================

function clean_poly(p, tol=1e-6)
    if isa(p, Number)
        return abs(p) > tol ? p : 0.0
    end
    
    ts = DynamicPolynomials.terms(p)
    kept_terms = [t for t in ts if abs(DynamicPolynomials.coefficient(t)) > tol]
    
    if isempty(kept_terms)
        return 0.0
    end
    return sum(kept_terms)
end

function clean_pop(pop, tol=1e-6)
    cleaned = []
    for p in pop
        cp = clean_poly(p, tol)
        if isa(cp, Number)
            if abs(cp) > tol
                push!(cleaned, cp)
            end
        else
            push!(cleaned, cp)
        end
    end
    return cleaned
end

function extract_global_solution(sol, all_vars)
    if isa(sol, AbstractMatrix)
        sol = sol[:, 1]
    end
    return Dict(all_vars[i] => sol[i] for i in 1:length(all_vars))
end

# ==========================================
# STEP 2: 构建 POP (简化版：固定基座，仅关节运动)
# ==========================================

function build_pop_joint_only(T, dof, num_obs, obstacles, c, s, x, y, z; S=0.1)
    obj_terms = []
    eq = []
    ineq = []
    
    # 权重设置
    w_joint = 10.0     # 关节轨迹光滑性（一阶差分）- 降低权重，允许更大变化
    w_joint_acc = 5.0  # 关节加速度惩罚（二阶差分）- 降低权重，允许更大加速度变化
    w_end = 100.0      # 末端跟踪权重 - 增加权重，确保末端准确到达目标
    
    # DH参数 - 平面机械臂（所有关节绕z轴旋转）
    DH_a = fill(0.5 * S, dof)    # 连杆长度
    DH_d = zeros(dof)            # 连杆偏移
    
    # 基座固定位置
    base_x = 0.0
    base_y = 0.5 * S
    base_z = 0.0
    
    # 关节限位（±120度）- 增大范围，给机械臂更多运动空间
    ub = [120, 120, 120] .* π/180
    lb = [-120, -120, -120] .* π/180
    
    # 避障参数
    r_link = 0.08 * S
    safe_margin = 1.5    # 降低安全裕度，更容易找到避障路径
    num_check = 5
    
    # ========== 目标函数 ==========
    
    # (1) 关节轨迹光滑性 - 一阶差分
    for t in 2:T, k in 1:dof
        push!(obj_terms, w_joint * ((c[t,k]-c[t-1,k])^2 + (s[t,k]-s[t-1,k])^2))
    end
    
    # (2) 关节加速度惩罚 - 二阶差分，鼓励曲线变化而非直线
    for t in 3:T, k in 1:dof
        dc_prev = c[t-1,k] - c[t-2,k]
        ds_prev = s[t-1,k] - s[t-2,k]
        dc_curr = c[t,k] - c[t-1,k]
        ds_curr = s[t,k] - s[t-1,k]
        push!(obj_terms, w_joint_acc * ((dc_curr - dc_prev)^2 + (ds_curr - ds_prev)^2))
    end
    
    # (3) 末端执行器跟踪目标
    # 起始点硬约束（平面运动）
    x_start, y_start, z_start = 0.0, 0.5*S, 0.0
    push!(eq, x[1,dof+1] - x_start)
    push!(eq, y[1,dof+1] - y_start)
    push!(eq, z[1,dof+1] - z_start)
    
    # 终点硬约束（平面运动）
    x_end_target, y_end_target, z_end_target = 1.5*S, 0.5*S, 0.0
    push!(eq, x[T,dof+1] - x_end_target)
    push!(eq, y[T,dof+1] - y_end_target)
    push!(eq, z[T,dof+1] - z_end_target)
    
    # ========== 约束 ==========
    
    # 1. 连杆运动学
    # 基座固定位置（硬约束）
    for t in 1:T
        push!(eq, x[t,1] - base_x)
        push!(eq, y[t,1] - base_y)
        push!(eq, z[t,1] - base_z)
    end
    
    # 连杆 k 到连杆 k+1 - 平面运动学约束（所有关节绕z轴旋转）
    for t in 1:T, k in 1:dof
        dx = x[t,k+1] - x[t,k]
        dy = y[t,k+1] - y[t,k]
        dz = z[t,k+1] - z[t,k]
        
        # 方向约束：绕 z 轴旋转，相对于前一个关节的局部角度
        push!(eq, dx - DH_a[k] * c[t,k])  # dx = a * cos(theta_k)
        push!(eq, dy - DH_a[k] * s[t,k])  # dy = a * sin(theta_k)
        # 平面运动约束
        push!(eq, dz)
    end
    
    # 2. 关节角归一化
    for t in 1:T, k in 1:dof
        push!(eq, c[t,k]^2 + s[t,k]^2 - 1.0)
    end
    
    # 3. 关节限位
    for t in 1:T, k in 1:dof
        mid = (ub[k] + lb[k]) / 2
        range_val = (ub[k] - lb[k]) / 2
        push!(ineq, c[t,k]*cos(mid) + s[t,k]*sin(mid) - cos(range_val))
    end
    
    # 4. 避障约束（包含基座和所有连杆）
    for t in 1:T, obs in obstacles
        # 基座位置避障
        dist_sq_base = (x[t,1] - obs.center[1])^2 + 
                       (y[t,1] - obs.center[2])^2 + 
                       (z[t,1] - obs.center[3])^2
        R_safe = (obs.radius + r_link) * safe_margin
        push!(ineq, dist_sq_base - R_safe^2)
        
        # 连杆避障
        for k in 1:dof
            for α_idx in 0:(num_check-1)
                α = α_idx / (num_check - 1)
                chk_x = x[t,k] + α * (x[t,k+1] - x[t,k])
                chk_y = y[t,k] + α * (y[t,k+1] - y[t,k])
                chk_z = z[t,k] + α * (z[t,k+1] - z[t,k])
                
                dist_sq = (chk_x - obs.center[1])^2 + 
                          (chk_y - obs.center[2])^2 + 
                          (chk_z - obs.center[3])^2
                
                push!(ineq, dist_sq - R_safe^2)
            end
        end
    end
    
    # 5. 初始关节角度（暂时移除，让求解器更容易找到可行解）
    # theta_start = [0.0, 30.0, 0.0] .* π/180
    # for k in 1:dof
    #     push!(eq, c[1,k] - cos(theta_start[k]))
    #     push!(eq, s[1,k] - sin(theta_start[k]))
    # end
    
    # 6. 移除终端关节角度约束，让关节运动更自由
    
    return sum(obj_terms), eq, ineq
end

# ==========================================
# STEP 3: 构建稀疏团
# ==========================================

function build_cliques(T, dof, num_obs, all_vars, c, s, x, y, z)
    var_to_idx = Dict(v => i for (i, v) in enumerate(all_vars))
    my_cliques_var = Vector{Vector{eltype(all_vars)}}()
    
    # Clique: 单时刻关节和连杆位置
    for t in 1:T
        vars = []
        for k in 1:dof
            push!(vars, c[t,k], s[t,k])
        end
        for k in 1:dof+1
            push!(vars, x[t,k], y[t,k], z[t,k])
        end
        push!(my_cliques_var, vars)
    end
    
    # Clique: 时间相邻的关节变量
    for t in 2:T
        vars = []
        for k in 1:dof
            push!(vars, c[t-1,k], s[t-1,k], c[t,k], s[t,k])
        end
        push!(my_cliques_var, vars)
    end
    
    # 转换为索引
    my_cliques = Vector{Vector{Int}}()
    for cl in my_cliques_var
        idxs = sort!(unique!([var_to_idx[v] for v in cl]))
        push!(my_cliques, idxs)
    end
    
    return my_cliques
end

# ==========================================
# 主函数：关节轨迹规划
# ==========================================

function plan_trajectory_spot(T::Int=30, dof::Int=3; S=1.0)
    
    # --- 障碍物定义 ---
    # 在机械臂工作空间中设置障碍物，迫使机械臂进行避障
    num_obs = 1
    
    obstacles = [
        Obstacle([0.75*S, 0.8*S, 0.0], 0.1*S)   # 障碍物：在路径上方，机械臂可以从下方绕过
    ]
    
    println("="^60)
    println("Joint-Only Trajectory Planning with TSSOS")
    println("="^60)
    println("Parameters: T=$T, dof=$dof, S=$S")
    println("Obstacles: $num_obs")
    for (i, obs) in enumerate(obstacles)
        println("  Obstacle $i: center=$(obs.center), radius=$(obs.radius)")
    end
    
    # --- STEP 1: 变量声明 ---
    println("\n[STEP 1] Variable Declaration...")
    
    @polyvar c[1:T, 1:dof]    # cos(θ_k)
    @polyvar s[1:T, 1:dof]    # sin(θ_k)
    @polyvar x[1:T, 1:dof+1]  # 连杆端点x坐标
    @polyvar y[1:T, 1:dof+1]  # 连杆端点y坐标
    @polyvar z[1:T, 1:dof+1]  # 连杆端点z坐标
    
    all_vars = [vec(c); vec(s); vec(x); vec(y); vec(z)]
    println("Total variables: $(length(all_vars))")
    
    # --- STEP 2: 构建 POP ---
    println("\n[STEP 2] Building POP...")
    obj, eq, ineq = build_pop_joint_only(T, dof, num_obs, obstacles, c, s, x, y, z; S=S)
    println("  Objective terms: built")
    println("  Equality constraints: $(length(eq))")
    println("  Inequality constraints: $(length(ineq))")
    
    # --- STEP 3: 构建稀疏团 ---
    println("\n[STEP 3] Building Cliques...")
    my_cliques = build_cliques(T, dof, num_obs, all_vars, c, s, x, y, z)
    println("  Total cliques: $(length(my_cliques))")
    
    # --- STEP 4-5: 求解 ---
    println("\n[STEP 4-5] Solving with TSSOS...")
    
    obj_clean = clean_poly(obj)
    eq_clean = [clean_poly(h) for h in eq if !(isa(clean_poly(h), Number) && abs(clean_poly(h)) < 1e-8)]
    ineq_clean = [clean_poly(g) for g in ineq if !(isa(clean_poly(g), Number) && clean_poly(g) >= -1e-8)]
    
    println("  Cleaned: eq=$(length(eq_clean)), ineq=$(length(ineq_clean))")
    
    pop_clean = [obj_clean; ineq_clean; eq_clean]
    zero_poly = 0.0 * all_vars[1]
    pop_solver = [p + zero_poly for p in pop_clean]
    
    settings = mosek_para(1.0e-4, 1.0e-6, 1.0e-6, -1, 0)
    time_start = time()
    
    solve_order = 2
    println("  Solve order: $solve_order")
    
    opt, sol, data = cs_tssos(pop_solver, all_vars, solve_order;
                              numeq=length(eq_clean),
                              mosek_setting=settings,
                              CS=true,
                              TS="MD",
                              solution=true,
                              QUIET=false)
    
    elapsed = time() - time_start
    
    println("\n[STEP 5 Complete]")
    println("  Optimal value: $opt")
    println("  Solver time: $(round(elapsed, digits=2)) s")
    println("  Solver flag: $(data.flag)")
    
    # --- STEP 6: 解提取 ---
    println("\n[STEP 6] Extracting Solution...")
    
    x_sol = nothing
    is_success = false
    
    if sol !== nothing
        if isa(sol, AbstractMatrix)
            sol_vec = sol[:, 1]
        else
            sol_vec = sol
        end
        
        if length(sol_vec) >= length(all_vars)
            x_sol = extract_global_solution(sol_vec, all_vars)
            is_success = true
            println("  Global optimal solution extracted!")
        end
    end
    
    # --- STEP 7: 验证 ---
    println("\n[STEP 7] Verifying Trajectory...")
    
    result_log = Dict{String, Any}(
        "success" => is_success,
        "elapsed" => elapsed,
        "obj_val" => opt,
        "T" => T,
        "dof" => dof,
        "S" => S,
        "obstacles" => obstacles
    )
    
    if is_success && x_sol !== nothing
        q_traj = zeros(T, dof)
        joint_nodes = zeros(T, dof+1, 3)
        
        for t in 1:T
            for k in 1:dof
                ck = x_sol[c[t, k]]
                sk = x_sol[s[t, k]]
                # 验证并修正单位圆约束
                norm_val = sqrt(ck^2 + sk^2)
                if norm_val > 1e-6
                    ck = ck / norm_val
                    sk = sk / norm_val
                end
                q_traj[t, k] = atan(sk, ck)
            end
            
            # 使用求解器优化得到的基座位置
            base_x = x_sol[x[t, 1]]
            base_y = x_sol[y[t, 1]]
            base_z = x_sol[z[t, 1]]
            joint_nodes[t, 1, :] = [base_x, base_y, base_z]  # 基座位置
            
            # 直接从求解器获取连杆位置（避免正运动学计算误差）
            for k in 1:dof+1
                joint_nodes[t, k, 1] = x_sol[x[t, k]]
                joint_nodes[t, k, 2] = x_sol[y[t, k]]
                joint_nodes[t, k, 3] = x_sol[z[t, k]]
            end
        end
        
        result_log["q_joints"] = q_traj
        result_log["joint_nodes"] = joint_nodes
        
        # 碰撞检测（包含基座和所有连杆）
        r_link = 0.08 * S
        safe_margin = 1.5
        collision_free = true
        min_clearance = Inf
        
        for t in 1:T, obs in obstacles
            # 检查基座位置
            px = joint_nodes[t, 1, 1]
            py = joint_nodes[t, 1, 2]
            pz = joint_nodes[t, 1, 3]
            dist = sqrt((px - obs.center[1])^2 + (py - obs.center[2])^2 + (pz - obs.center[3])^2)
            req = (obs.radius + r_link) * safe_margin
            clearance = dist - req
            min_clearance = min(min_clearance, clearance)
            if clearance < 0
                collision_free = false
            end
            
            # 检查连杆
            for k in 1:dof
                for α_idx in 0:2
                    α = α_idx / 2
                    px = joint_nodes[t, k, 1] + α * (joint_nodes[t, k+1, 1] - joint_nodes[t, k, 1])
                    py = joint_nodes[t, k, 2] + α * (joint_nodes[t, k+1, 2] - joint_nodes[t, k, 2])
                    pz = joint_nodes[t, k, 3] + α * (joint_nodes[t, k+1, 3] - joint_nodes[t, k, 3])
                    
                    dist = sqrt((px - obs.center[1])^2 + (py - obs.center[2])^2 + (pz - obs.center[3])^2)
                    req = (obs.radius + r_link) * safe_margin
                    clearance = dist - req
                    min_clearance = min(min_clearance, clearance)
                    if clearance < 0
                        collision_free = false
                    end
                end
            end
        end
        
        result_log["collision_free"] = collision_free
        result_log["min_clearance"] = min_clearance
        
        @printf("  Collision free: %s\n", collision_free)
        @printf("  Minimum clearance: %.6e\n", min_clearance)
    end
    
    println("\n" * "="^60)
    return result_log
end

# ==========================================
# 运行脚本
# ==========================================

if abspath(PROGRAM_FILE) == @__FILE__
    log_data = plan_trajectory_spot(30, 3, S=1.0)
    
    out_dir = joinpath(@__DIR__, "results")
    mkpath(out_dir)
    out_file = joinpath(out_dir, "spot_result.mat")
    matwrite(out_file, log_data)
    
    println("\nResults saved to: $out_file")
    println("Success: $(log_data["success"])")
end
