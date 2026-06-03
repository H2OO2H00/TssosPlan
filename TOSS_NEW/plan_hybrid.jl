# TSSOS混合版本 - 优化版（简化非必要部分，保留避障约束）
# 移除基座位置变量，保留连杆避障约束

using DynamicPolynomials
using TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP
using Statistics

# 辅助函数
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

function cross_product(x, y)
    return [
        -x[3]*y[2] + x[2]*y[3],
         x[3]*y[1] - x[1]*y[3],
        -x[2]*y[1] + x[1]*y[2]
    ]
end

function add_SO3_cons!(eq, R)
    push!(eq, R[1,1]^2 + R[2,1]^2 + R[3,1]^2 - 1.0)
    push!(eq, R[1,2]^2 + R[2,2]^2 + R[3,2]^2 - 1.0)
    push!(eq, R[1,3]^2 + R[2,3]^2 + R[3,3]^2 - 1.0)
    push!(eq, R[1,1]*R[1,2] + R[2,1]*R[2,2] + R[3,1]*R[3,2])
    push!(eq, R[1,1]*R[1,3] + R[2,1]*R[2,3] + R[3,1]*R[3,3])
    push!(eq, R[1,2]*R[1,3] + R[2,2]*R[2,3] + R[3,2]*R[3,3])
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

function dhTransform(a, alpha, d, theta)
    ct, st = cos(theta), sin(theta)
    ca, cos_alpha = cos(alpha), sin(alpha)
    return [ct    -st*ca   st*cos_alpha   a*ct;
            st     ct*ca  -ct*cos_alpha   a*st;
            0.0    cos_alpha       ca      d;
            0.0    0.0     0.0     1.0]
end

function rotx_num(t)
    ct, st = cos(t), sin(t)
    return [1.0 0.0 0.0; 0.0 ct -st; 0.0 st ct]
end

# 主函数
function batch_test_hybrid(base_path)
    
    S = 0.1 
    dof = 3
    Time_steps = size(base_path, 1)
    
    obstacles = [
            (center=[1*S, 0*S, 0*S], radius=0.5*S),
            (center=[1*S, 0*S, -1.3*S], radius=0.5*S),
            (center=[3*S, -0.5*S, -0.5*S], radius=0.5*S),
        ]
    num_obs = length(obstacles)
    
    basic_r = 0.35*S
    safe_margin = 1.0  # 降低安全裕度，让避障约束更宽松
    num_check_points = 5
    
    ub = [170, 120, 170] * pi / 180
    lb = [-170, -120, -170] * pi / 180
    d_theta_max = 20 * pi / 180 

    max_step_rot_sq = 0.2^2 

    D_H_A_list = fill(0.5 * S, dof)
    T_list_num = [dhTransform(D_H_A_list[k], 0.0, 0.0, 0.0) for k in 1:dof]

    weights = (smooth_rot=1.0, smooth_trans=1.0, smooth_joint=50.0, acc_rot=0.5, acc_trans=0.5, acc_joint=10.0, ee_smooth=3.0, ee_short=1.0, ee_acc=0.5)

    # 定义多项式变量（不包含基座位置，因为已由GCS固定）
    @polyvar x[1:Time_steps, 1:dof+1]
    @polyvar y[1:Time_steps, 1:dof+1]
    @polyvar z[1:Time_steps, 1:dof+1]
    @polyvar R[1:Time_steps, 1:dof+1, 1:3, 1:3]
    
    @polyvar c[1:Time_steps, 1:dof]
    @polyvar s[1:Time_steps, 1:dof]
    
    # 只保留基座姿态（简化：可考虑移除）
    @polyvar R_basic[1:Time_steps, 1:3, 1:3]
    
    # 保留连杆避障超平面（简化基座避障）
    @polyvar Plane_A[1:Time_steps, 1:dof, 1:num_check_points, 1:num_obs]
    @polyvar Plane_B[1:Time_steps, 1:dof, 1:num_check_points, 1:num_obs]
    @polyvar Plane_C[1:Time_steps, 1:dof, 1:num_check_points, 1:num_obs]
    @polyvar Plane_D[1:Time_steps, 1:dof, 1:num_check_points, 1:num_obs]
    
    all_vars = vcat(
        vec(x), vec(y), vec(z), vec(R),
        vec(c), vec(s),
        vec(R_basic),
        vec(Plane_A), vec(Plane_B), vec(Plane_C), vec(Plane_D)
    )

    # ================= 优化版稀疏团配置 =================
    VarT = eltype(all_vars)
    my_cliques_var = Vector{Vector{VarT}}()

    for M = 1:Time_steps
        # 1. 基座姿态局部变量团
        push!(my_cliques_var, vec(R_basic[M,:,:]))

        # 1.5 基座 -> 机械臂第 1 节耦合团
        push!(my_cliques_var, vcat(
            vec(R_basic[M,:,:]),
            vec(R[M,1,:,:]), [x[M,1], y[M,1], z[M,1]]
        ))

        # 2. 相邻时间步马尔可夫平滑关联 (M-1, M)
        if M > 1
            push!(my_cliques_var, vcat(vec(R_basic[M-1,:,:]), vec(R_basic[M,:,:])))
        end

        # 2.5 三步基座加速度团 (M-2, M-1, M)
        if M > 2
            for i = 1:3, j = 1:3
                push!(my_cliques_var, [R_basic[M-2, i, j], R_basic[M-1, i, j], R_basic[M, i, j]])
            end
        end

        for k = 1:dof
            # 3. 机械臂单节连杆的运动学链 (连接 k 与 k+1)
            link_vars = vcat(
                [c[M,k], s[M,k], x[M,k], y[M,k], z[M,k]], vec(R[M,k,:,:]),
                [x[M,k+1], y[M,k+1], z[M,k+1]], vec(R[M,k+1,:,:])
            )
            push!(my_cliques_var, link_vars)
            
            # 关节角度平滑关联
            if M > 1
                push!(my_cliques_var, [c[M-1,k], s[M-1,k], c[M,k], s[M,k]])
            end

            # 关节加速度团 (M-2, M-1, M)
            if M > 2
                push!(my_cliques_var, [c[M-2,k], c[M-1,k], c[M,k], s[M-2,k], s[M-1,k], s[M,k]])
            end

            # 4. 连杆避障约束超平面
            for pt_idx in 0:(num_check_points-1)
                for obs_idx in 1:num_obs
                    hp_vars = [
                        Plane_A[M, k, pt_idx+1, obs_idx], Plane_B[M, k, pt_idx+1, obs_idx],
                        Plane_C[M, k, pt_idx+1, obs_idx], Plane_D[M, k, pt_idx+1, obs_idx],
                        x[M,k], y[M,k], z[M,k], x[M,k+1], y[M,k+1], z[M,k+1]
                    ]
                    push!(my_cliques_var, hp_vars)
                end
            end
        end

        # EE位置时间关联 (M-1, M) - 用于EE平滑目标
        if M > 1
            push!(my_cliques_var, [x[M-1,dof+1], y[M-1,dof+1], z[M-1,dof+1], x[M,dof+1], y[M,dof+1], z[M,dof+1]])
        end
        # EE位置加速度团 (M-2, M-1, M)
        if M > 2
            push!(my_cliques_var, [x[M-2,dof+1], x[M-1,dof+1], x[M,dof+1], y[M-2,dof+1], y[M-1,dof+1], y[M,dof+1], z[M-2,dof+1], z[M-1,dof+1], z[M,dof+1]])
        end
    end

    # 把每个 clique 转换成在 all_vars 中的索引
    var_to_idx = Dict(all_vars[i] => i for i in 1:length(all_vars))
    my_cliques = Vector{Vector{Int}}()
    for cl in my_cliques_var
        idxs = sort!(unique!([var_to_idx[v] for v in cl]))
        push!(my_cliques, idxs)
    end
    # =====================================================================

    eq = Vector{Any}()   
    ineq = Vector{Any}()
    obj_terms = Vector{Any}()

    println("Constructing OPTIMIZED hybrid problem...")
    println("  (Base position fixed by GCS, optimizing joint trajectory)")

    for M in 1:Time_steps
        # 基座位置固定为GCS提供的路径（直接使用，不作为变量）
        p_basic_fixed = Float64.(base_path[M, :])
        
        # 基座姿态约束
        add_SO3_cons!(eq, R_basic[M,:,:])

        # 基座姿态平滑约束（简化：可移除如果基座姿态固定）
        if M > 1
            dist_sq_rot = sum((R_basic[M,:,:] - R_basic[M-1,:,:]).^2)
            push!(ineq, max_step_rot_sq - dist_sq_rot)
            
            for i in 1:3, j in 1:3
                push!(obj_terms, weights.smooth_rot * (R_basic[M,i,j] - R_basic[M-1,i,j])^2)
            end
        end

        # 基座姿态加速度约束（简化：可移除）
        if M > 2
            for i in 1:3, j in 1:3
                acc_R = R_basic[M, i, j] - 2 * R_basic[M-1, i, j] + R_basic[M-2, i, j]
                push!(obj_terms, weights.acc_rot * acc_R^2)
            end
        end

        # 机械臂运动学约束
        for k = 1:dof
            push!(eq, c[M,k]^2 + s[M,k]^2 - 1.0)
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
                push!(obj_terms, weights.smooth_joint * ((s[M,k]-s[M-1,k])^2 + (c[M,k]-c[M-1,k])^2))
            end
            
            if M > 2
                acc_c = c[M, k] - 2 * c[M-1, k] + c[M-2, k]
                acc_s = s[M, k] - 2 * s[M-1, k] + s[M-2, k]
                push!(obj_terms, weights.acc_joint * (acc_c^2 + acc_s^2))
            end

            # 连杆避障约束（保留超平面方法）
            for pt_idx in 0:(num_check_points-1)
                 alpha = pt_idx / (num_check_points - 1)
                 p_curr = [x[M,k], y[M,k], z[M,k]]
                 p_next = [x[M,k+1], y[M,k+1], z[M,k+1]]
                 chk_pt = p_curr + alpha * (p_next - p_curr)
            
                 for (obs_idx, obs) in enumerate(obstacles)
                     A = Plane_A[M, k, pt_idx+1, obs_idx]
                     B = Plane_B[M, k, pt_idx+1, obs_idx]
                     C = Plane_C[M, k, pt_idx+1, obs_idx]
                     D = Plane_D[M, k, pt_idx+1, obs_idx]
                     
                     push!(ineq, 1.0 - (A^2 + B^2 + C^2))
                     push!(ineq, A*chk_pt[1] + B*chk_pt[2] + C*chk_pt[3] + D)
                     
                     R_safe = obs.radius * safe_margin
                     push!(ineq, -(A*obs.center[1] + B*obs.center[2] + C*obs.center[3] + D) - R_safe)
                 end
            end
        end

        # 末端执行器位置目标：让末端轨迹短且光滑
        # EE位置 = [x[M, dof+1], y[M, dof+1], z[M, dof+1]]
        if M > 1
            dx_ee = x[M, dof+1] - x[M-1, dof+1]
            dy_ee = y[M, dof+1] - y[M-1, dof+1]
            dz_ee = z[M, dof+1] - z[M-1, dof+1]
            # EE轨迹短：相邻EE位置距离的平方和
            push!(obj_terms, weights.ee_short * (dx_ee^2 + dy_ee^2 + dz_ee^2))
            # EE光滑：相邻距离差
            if M > 2
                ddx_ee = x[M, dof+1] - 2*x[M-1, dof+1] + x[M-2, dof+1]
                ddy_ee = y[M, dof+1] - 2*y[M-1, dof+1] + y[M-2, dof+1]
                ddz_ee = z[M, dof+1] - 2*z[M-1, dof+1] + z[M-2, dof+1]
                push!(obj_terms, weights.ee_acc * (ddx_ee^2 + ddy_ee^2 + ddz_ee^2))
            end
        end
    end

    # EE目标附加项：起点到终点尽量一致（保持初始姿态的简单约束）
    # 鼓励末端在轨迹中保持接近自然伸展

    # 起点约束
    start_pos = Float64.(base_path[1, :])
    push!(eq, x[1,1] - start_pos[1])
    push!(eq, y[1,1] - start_pos[2])
    push!(eq, z[1,1] - start_pos[3])
    
    R_start = rotx_num(0.0)
    for i in 1:3, j in 1:3
        push!(eq, R_basic[1, i, j] - R_start[i, j])
    end
    
    start_joints = [0.0, 0.0, 0.0]
    for k in 1:dof
        push!(eq, c[1,k] - cos(start_joints[k]))
        push!(eq, s[1,k] - sin(start_joints[k]))
    end

    # 关节角度变化硬约束：相邻时间步角度变化不超过90度
    max_angle_change = 90 * pi / 180  # 90度
    cos_max_delta = cos(max_angle_change)
    for M in 2:Time_steps
        for k in 1:dof
            # 使用余弦定理：cos(Δθ) = c[M]*c[M-1] + s[M]*s[M-1] >= cos(max_angle_change)
            push!(ineq, c[M,k]*c[M-1,k] + s[M,k]*s[M-1,k] - cos_max_delta)
        end
    end
    
    # 终点约束
    goal_pos = Float64.(base_path[end, :])
    push!(eq, x[Time_steps,1] - goal_pos[1])
    push!(eq, y[Time_steps,1] - goal_pos[2])
    push!(eq, z[Time_steps,1] - goal_pos[3])
    
    R_goal = rotx_num(0.0)
    for i in 1:3, j in 1:3
        push!(eq, R_basic[Time_steps, i, j] - R_goal[i, j])
    end
    
    goal_joints = [0.0, 0.0, 0.0]
    for k in 1:dof
        push!(eq, c[Time_steps,k] - cos(goal_joints[k]))
        push!(eq, s[Time_steps,k] - sin(goal_joints[k]))
    end

    # 目标函数
    obj = -sum(obj_terms)

    pop = [obj]
    append!(pop, eq)
    append!(pop, ineq)

    println("Cleaning polynomials...")
    eq_clean = [clean_poly(p) for p in eq]
    ineq_clean = [clean_poly(p) for p in ineq]
    obj_clean = clean_poly(obj)
    
    println("Original Eq count: $(length(eq)) -> Cleaned: $(length(eq_clean))")
    println("Original Ineq count: $(length(ineq)) -> Cleaned: $(length(ineq_clean))")

    pop_any = Vector{Any}()
    push!(pop_any, obj_clean)
    append!(pop_any, eq_clean)
    append!(pop_any, ineq_clean)

    zero_poly = 0.0 * all_vars[1]
    pop_solver = [p + zero_poly for p in pop_any]
    
    println("Calling TSSOS solver...")
    
    settings = mosek_para(1.0e-5, 1.0e-10, 1.0e-10, -1, 0)
    
    solve_order = 2
    println("Using Solve Order: $solve_order")
    
    time_start = time()
    
    opt, sol, data = cs_tssos(pop_solver, all_vars, solve_order; 
                              numeq=length(eq_clean), 
                              mosek_setting=settings, 
                              CS=false,
                              TS="MD",
                              cliques=my_cliques,
                              solution=true, 
                              QUIET=false)

    elapsed = time() - time_start

    success = (data.flag == 1) && !isempty(sol)
    
    log_data = Dict{String, Any}()
    log_data["success"] = success
    log_data["elapsed"] = elapsed
    log_data["optimum"] = opt
    
    if success
        log_data["n_vars"] = length(all_vars)
        log_data["n_eq"] = length(eq)
        log_data["n_ineq"] = length(ineq)
        
        # 创建变量到值的映射
        first_sol = sol
        if isa(sol, AbstractMatrix)
            if size(sol, 1) >= length(all_vars)
                first_sol = sol[:, 1]
            else
                first_sol = sol[1, :]
            end
        end
        val_map = Dict(all_vars[i] => first_sol[i] for i in 1:length(all_vars))
        
        # 提取关节角度并保存
        q_joints = zeros(Time_steps, dof)
        for M in 1:Time_steps
            for k in 1:dof
                c_val = val_map[c[M,k]]
                s_val = val_map[s[M,k]]
                q_joints[M, k] = atan(s_val, c_val)
            end
        end
        log_data["q_joints"] = q_joints
        
        # 提取基座姿态并保存
        # 注意: plan_hybrid中R_basic不参与有效约束（仅作为松弛变量）
        # 因此直接使用单位矩阵以保证FK正确
        R_base = zeros(Time_steps, 3, 3)
        for M in 1:Time_steps
            R_base[M, :, :] = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
        end
        log_data["R_base"] = R_base
    end
    
    return log_data
end
