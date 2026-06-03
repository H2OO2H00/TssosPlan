using DynamicPolynomials
using TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP
using Statistics

# ==========================================
# 1. 辅助函数
# ==========================================

function clean_poly(p, tol=1e-8)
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

function Joint2SE3(c, s, x, y, z)
    return [c -s 0 (c*x - s*y);
            s  c 0 (s*x + c*y);
            0  0 1 z;
            0  0 0 1]
end

function make_SE3(R, x, y, z)
    return [R[1,1] R[1,2] R[1,3] x;
            R[2,1] R[2,2] R[2,3] y;
            R[3,1] R[3,2] R[3,3] z;
            0      0      0      1]
end

function rotx_num(t)
    ct, st = cos(t), sin(t)
    return [1.0 0.0 0.0; 0.0 ct -st; 0.0 st ct]
end

function cross_product(x, y)
    return [
        -x[3]*y[2] + x[2]*y[3],
         x[3]*y[1] - x[1]*y[3],
        -x[2]*y[1] + x[1]*y[2]
    ]
end

function dhTransform(a, alpha, d, theta)
    ct, st = cos(theta), sin(theta)
    ca, sa = cos(alpha), sin(alpha)
    return [ct    -st*ca   st*sa   a*ct;
            st     ct*ca  -ct*sa   a*st;
            0.0    sa      ca      d;
            0.0    0.0     0.0     1.0]
end

# [修正] 恢复完整的 SO3 约束 (包含 Cross Product)
# 在低阶 SOS 松弛中，必须有 Cross Product 才能锁住几何结构
function add_SO3_cons!(eq, R)
    # 1. 正交归一 (Orthogonality & Norm)
    push!(eq, R[1,1]^2 + R[2,1]^2 + R[3,1]^2 - 1.0)
    push!(eq, R[1,2]^2 + R[2,2]^2 + R[3,2]^2 - 1.0)
    push!(eq, R[1,3]^2 + R[2,3]^2 + R[3,3]^2 - 1.0)
    
    push!(eq, R[1,1]*R[1,2] + R[2,1]*R[2,2] + R[3,1]*R[3,2])
    push!(eq, R[1,1]*R[1,3] + R[2,1]*R[2,3] + R[3,1]*R[3,3])
    push!(eq, R[1,2]*R[1,3] + R[2,2]*R[2,3] + R[3,2]*R[3,3])
    
    # 2. 手性约束 (Cross Product) - 防止旋转矩阵崩塌或翻转
    cp = cross_product(R[:,1], R[:,2])
    push!(eq, cp[1] - R[1,3])
    push!(eq, cp[2] - R[2,3])
    push!(eq, cp[3] - R[3,3])
end

function add_SE3_tran_cons!(eq, T_left, T_right)
    for i in 1:3
        for j in 1:4
            push!(eq, T_left[i,j] - T_right[i,j])
        end
    end
end

# ==========================================
# 2. 主逻辑函数 (Fix Base Jitter)
# ==========================================

function batch_test_fixed(Time)

    # --- 全局缩放因子 S ---
    S = 0.1 
    dof = 3
    
    obstacles = [
            (center=[1*S, 0*S, 0*S], radius=0.5*S),
            (center=[1*S, 0*S, -1.3*S], radius=0.5*S),
            (center=[3*S, -0.5*S, -0.5*S], radius=0.5*S),
        ]
    
    basic_r = 0.35*S
    safe_margin = 1.1
    num_check_points = 3
    
    ub = [170, 120, 170] * pi / 180
    lb = [-170, -120, -170] * pi / 180
    d_theta_max = 20 * pi / 180 

    # [修正] 收紧步长限制，防止单步跳变过大
    # 0.4*S^2 (scaled) => 实际上允许单步移动相当大的距离
    # 建议稍微收紧一点，或者单纯依赖 Objective Function 的平滑
    max_step_pos_sq = 0.3 * S^2 
    max_step_rot_sq = 0.2^2 

    # DH 参数
    D_H_A_list     = fill(0.5 * S, dof)
    D_H_Alpha_list = fill(0.0, dof)
    D_H_D_list     = fill(0.0, dof) 
    D_H_theta_list = fill(0.0, dof)
    
    T_list_num = [dhTransform(D_H_A_list[k], D_H_Alpha_list[k], D_H_D_list[k], D_H_theta_list[k]) for k in 1:dof]

    # 初始与目标设置
    R_start_val = [0.0 0.0 1.0; 
                   0.0 1.0 0.0; 
                  -1.0 0.0 0.0]
    X_base_0 = [R_start_val ([-0.65; 0.0; 0.0] .* S); 0 0 0 1] 
    T_base_offset = [Matrix(1.0I, 3, 3) ([0.5; 0.0; 0.0] .* S); 0 0 0 1]

    theta_start_vals = [0.0, 0.0, 0.0]
    theta_target = [-0.5, 0.5, 1.0]

    X_base_target_num = [rotx_num(0.0) ([2.0; 0.0; 0.0] .* S); 0 0 0 1]
    X_0_target = X_base_target_num * T_base_offset
    X_end_target = copy(X_0_target)
    for k = 1:dof
        c, s = cos(theta_target[k]), sin(theta_target[k])
        Act = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1]
        X_end_target = X_end_target * Act * T_list_num[k]
    end
    
    println("Goal Position (Scaled): ", round.(X_end_target[1:3, 4]'; digits=4))

    # --- 变量定义 ---
    @polyvar R_basic[1:Time, 1:3, 1:3]
    @polyvar p_basic[1:Time, 1:3]
    @polyvar R[1:Time, 1:dof+1, 1:3, 1:3]
    @polyvar c[1:Time, 1:dof]
    @polyvar s[1:Time, 1:dof]
    @polyvar x[1:Time, 1:dof+1]
    @polyvar y[1:Time, 1:dof+1]
    @polyvar z[1:Time, 1:dof+1]

    all_vars = [vec(R_basic); vec(p_basic); vec(R); vec(c); vec(s); vec(x); vec(y); vec(z)]

    # --- 约束构建 ---
    eq = Vector{Any}()   
    ineq = Vector{Any}()
    obj_terms = Vector{Any}() 


    weights = (
        base=1.0, 
        trans=1.0, 
        smooth_rot=2.0,        # 10 -> 2
        smooth_trans=2.0,      # 40 -> 2  ← 关键
        joint=5.0,             # 40 -> 5
        acc_trans=5.0,         # 50 -> 5  ← 关键
        acc_rot=1.0,    
        acc_joint=2.0    
    )
    # 1. 初始状态约束
    for i in 1:3, j in 1:3
        push!(eq, R_basic[1, i, j] - X_base_0[i, j])
    end
    for i in 1:3
        push!(eq, p_basic[1, i] - X_base_0[i, 4])
    end
    for k = 1:dof
        push!(eq, c[1, k] - cos(theta_start_vals[k]))
        push!(eq, s[1, k] - sin(theta_start_vals[k]))
    end

    world_bound_sq = (5.0 * S)^2 
    for M = 1:Time
        push!(ineq, world_bound_sq - p_basic[M, 1]^2)
        push!(ineq, world_bound_sq - p_basic[M, 2]^2)
        push!(ineq, world_bound_sq - p_basic[M, 3]^2)
    end

    for M = 1:Time
        X_basic = make_SE3(R_basic[M,:,:], p_basic[M,1], p_basic[M,2], p_basic[M,3])
        X_0 = X_basic * T_base_offset

        for i in 1:3, j in 1:3
            push!(eq, R[M, 1, i, j] - X_0[i, j])
        end
        push!(eq, x[M, 1] - X_0[1, 4])
        push!(eq, y[M, 1] - X_0[2, 4])
        push!(eq, z[M, 1] - X_0[3, 4])
        
        # [恢复] 完整的 SO3 约束
        add_SO3_cons!(eq, R_basic[M,:,:])

        if M > 1
            # 平滑约束 (Inequality)
            dist_sq_pos = (p_basic[M,1] - p_basic[M-1,1])^2 + 
                          (p_basic[M,2] - p_basic[M-1,2])^2 + 
                          (p_basic[M,3] - p_basic[M-1,3])^2
            push!(ineq, max_step_pos_sq - dist_sq_pos)

            dist_sq_rot = sum((R_basic[M,:,:] - R_basic[M-1,:,:]).^2)
            push!(ineq, max_step_rot_sq - dist_sq_rot)
            
            # [Objective] 强力平滑
            for i in 1:3, j in 1:3
                push!(obj_terms, weights.smooth_rot * (R_basic[M,i,j] - R_basic[M-1,i,j])^2)
            end
            for i in 1:3
                push!(obj_terms, weights.smooth_trans * (p_basic[M,i] - p_basic[M-1,i])^2)
            end
        end

        if M > 2
            # 加速度约束
            for i in 1:3
                acc_p = p_basic[M, i] - 2 * p_basic[M-1, i] + p_basic[M-2, i]
                push!(obj_terms, weights.acc_trans * acc_p^2)
            end
            for i in 1:3, j in 1:3
                acc_R = R_basic[M, i, j] - 2 * R_basic[M-1, i, j] + R_basic[M-2, i, j]
                push!(obj_terms, weights.acc_rot * acc_R^2)
            end
        end

        # 基座避障
        p_curr_base = [p_basic[M,1], p_basic[M,2], p_basic[M,3]]
        for obs in obstacles
            dist_sq = (p_curr_base[1]-obs.center[1])^2 + (p_curr_base[2]-obs.center[2])^2 + (p_curr_base[3]-obs.center[3])^2
            min_dist_sq = ((obs.radius + basic_r) * safe_margin)^2
            push!(ineq, dist_sq - min_dist_sq)
        end

        for k = 1:dof
            push!(eq, c[M,k]^2 + s[M,k]^2 - 1.0)
            
            # 关节角范围
            push!(ineq, 1.0 - c[M,k]^2)
            push!(ineq, 1.0 - s[M,k]^2)
            
            X_k = make_SE3(R[M,k,:,:], x[M,k], y[M,k], z[M,k])
            X_kp1 = make_SE3(R[M,k+1,:,:], x[M,k+1], y[M,k+1], z[M,k+1])
            Act = Joint2SE3(c[M,k], s[M,k], 0, 0, 0)
            
            RHS = X_k * Act * T_list_num[k]
            add_SE3_tran_cons!(eq, X_kp1, RHS)
            add_SO3_cons!(eq, R[M,k+1,:,:])

            mid_val = (ub[k] + lb[k]) / 2
            range_val = (ub[k] - lb[k]) / 2
            push!(ineq, c[M,k] * cos(mid_val) + s[M,k] * sin(mid_val) - cos(range_val))

            if M > 1
                push!(ineq, c[M,k]*c[M-1,k] + s[M,k]*s[M-1,k] - cos(d_theta_max))
                push!(obj_terms, weights.joint * ((s[M,k]-s[M-1,k])^2 + (c[M,k]-c[M-1,k])^2))
            end
            
            if M > 2
                acc_c = c[M, k] - 2 * c[M-1, k] + c[M-2, k]
                acc_s = s[M, k] - 2 * s[M-1, k] + s[M-2, k]
                push!(obj_terms, weights.acc_joint * (acc_c^2 + acc_s^2))
            end

            # 连杆避障
            for pt_idx in 0:(num_check_points-1)
                 alpha = pt_idx / (num_check_points - 1)
                 p_curr = [x[M,k], y[M,k], z[M,k]]
                 p_next = [x[M,k+1], y[M,k+1], z[M,k+1]]
                 chk_pt = p_curr + alpha * (p_next - p_curr)
            
                 for obs in obstacles
                     dist_sq = (chk_pt[1]-obs.center[1])^2 + (chk_pt[2]-obs.center[2])^2 + (chk_pt[3]-obs.center[3])^2
                     min_dist_sq = (obs.radius * safe_margin)^2
                     push!(ineq, dist_sq - min_dist_sq)
                 end
            end
        end
    end

    # 终点约束
    push!(eq, p_basic[Time, 1] - X_base_target_num[1, 4])
    push!(eq, p_basic[Time, 2] - X_base_target_num[2, 4])
    push!(eq, p_basic[Time, 3] - X_base_target_num[3, 4])

    for i in 1:3, j in 1:3
        push!(eq, R_basic[Time, i, j] - X_base_target_num[i, j])
    end

    for i in 1:3, j in 1:3
        push!(eq, R[Time, dof+1, i, j] - X_end_target[i, j])
    end
    push!(eq, x[Time, dof+1] - X_end_target[1, 4])
    push!(eq, y[Time, dof+1] - X_end_target[2, 4])
    push!(eq, z[Time, dof+1] - X_end_target[3, 4])

    # --- 4. 求解 ---
    println("Constructing optimization problem...")
    
    obj_func = sum(obj_terms)
    
    println("Cleaning polynomials...")
    obj_func_clean = clean_poly(obj_func)
    
    eq_clean = []
    for p in eq
        cp = clean_poly(p)
        if !(isa(cp, Number) && abs(cp) < 1e-8)
            push!(eq_clean, cp)
        end
    end

    ineq_clean = []
    for p in ineq
        cp = clean_poly(p)
        if !(isa(cp, Number) && cp >= -1e-8)
            push!(ineq_clean, cp)
        end
    end

    println("Original Eq count: $(length(eq)) -> Cleaned: $(length(eq_clean))")
    println("Original Ineq count: $(length(ineq)) -> Cleaned: $(length(ineq_clean))")

    pop_any = Vector{Any}()
    push!(pop_any, obj_func_clean)
    append!(pop_any, ineq_clean)
    append!(pop_any, eq_clean)
    
    zero_poly = 0.0 * all_vars[1]
    pop_solver = [p + zero_poly for p in pop_any]
    
    println("Calling TSSOS solver...")
    
    settings = mosek_para(1.0e-5, 1.0e-10, 1.0e-10, -1, 0)
    
    # 保持 Order 2，如果还是不行，请改成 3
    solve_order = 3
    println("Using Solve Order: $solve_order")
    
    time_start = time()
    opt, sol, data = cs_tssos(pop_solver, all_vars, solve_order; 
                              numeq=length(eq_clean), 
                              mosek_setting=settings, 
                              CS="NC", 
                              TS="MD", 
                              solution=true, 
                              QUIET=false)
    elapsed = time() - time_start

    # --- 5. 结果处理 ---
    is_success = (data.flag == 1) && (sol !== nothing) && (!isempty(sol))
    
    result_log = Dict{String, Any}(
        "dof" => dof,
        "Time" => Time,
        "success" => is_success,
        "elapsed" => elapsed,
        "obj_val" => opt,
        "S" => S,
        "X_base_start" => X_base_0,
        "X_end_target" => X_end_target,
        "theta_target" => theta_target,
        "obstacles" => obstacles
    )

    if sol !== nothing && !isempty(sol)
        println("\n" * "="^30 * " RESULT VERIFICATION " * "="^30)
        first_sol = sol
        val_map = Dict(all_vars[i] => first_sol[i] for i in 1:length(all_vars))
        
        # 提取轨迹
        p_traj = zeros(Time, 3)
        q_traj = zeros(Time, dof)
        R_traj = zeros(Time, 3, 3)

        for t=1:Time
            for i=1:3; p_traj[t,i] = val_map[p_basic[t,i]]; end
            for k=1:dof
                ck = val_map[c[t,k]]
                sk = val_map[s[t,k]]
                q_traj[t,k] = atan(sk, ck)
            end
            for i=1:3, j=1:3; R_traj[t,i,j] = val_map[R_basic[t,i,j]]; end
        end

        # 验证
        pos_target_scaled = X_end_target[1:3, 4]
        # 重算末端位置
        R_base_end = R_traj[Time,:,:]
        p_base_end = p_traj[Time,:]
        T_curr = make_SE3(R_base_end, p_base_end...) * T_base_offset
        for k = 1:dof
            c_k, s_k = cos(q_traj[Time,k]), sin(q_traj[Time,k])
            Act = Joint2SE3(c_k, s_k, 0, 0, 0)
            T_curr = T_curr * Act * T_list_num[k]
        end
        pos_comput_scaled = T_curr[1:3, 4]

        err_real = norm((pos_target_scaled - pos_comput_scaled) ./ S)
        @printf("End-Effector Pos Error (Real): %.6e meters\n", err_real)

        println("\nBase Position Trajectory (Scaled):")
        for t=1:Time
            @printf("T=%d: [%.4f, %.4f, %.4f]\n", t, p_traj[t,1], p_traj[t,2], p_traj[t,3])
        end

        # 保存数据
        result_log["p_base"] = p_traj ./ S
        result_log["q_joints"] = q_traj
        result_log["R_base"] = R_traj
        result_log["sol"] = first_sol
        
        println("Optimization Success!")
    else
        println("Optimization Failed or Infeasible.")
    end
    println("="^50)
    return result_log
end

# ==========================================
# 3. 运行脚本
# ==========================================

log_data = batch_test_fixed(8)
file_name = "log_fixed_base_3_12.mat"
matwrite(file_name, log_data)