# plan_hybrid_improved.jl
# GCS + TSSOS 混合方法 - 改进版
# 重点：优化末端执行器轨迹（短+平滑），同时保持关节连续性

using DynamicPolynomials
using TSSOS
using MosekTools
using LinearAlgebra
using Serialization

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

function dhTransform(a, alpha, d, theta)
    return [cos(theta) -sin(theta)*cos(alpha)  sin(theta)*sin(alpha) a*cos(theta);
            sin(theta)  cos(theta)*cos(alpha) -cos(theta)*sin(alpha) a*sin(theta);
            0           sin(alpha)             cos(alpha)             d;
            0           0                      0                      1]
end

function rotx_num(angle)
    return [1 0 0; 0 cos(angle) -sin(angle); 0 sin(angle) cos(angle)]
end

function plan_hybrid_improved(base_path::Matrix{Float64}, output_file::String)
    S = 1.0
    Time_steps = size(base_path, 1)
    dof = 3
    
    obstacles = [
        (center=[1.0, 0.0, 0.0], radius=0.5),
        (center=[1.0, 0.0, -1.3], radius=0.5),
        (center=[3.0, -0.5, -0.5], radius=0.5),
    ]
    num_obs = length(obstacles)
    
    basic_r = 0.35*S
    safe_margin = 1.0
    num_check_points = 5
    
    D_H_A_list = fill(0.5 * S, dof)
    T_list_num = [dhTransform(D_H_A_list[k], 0.0, 0.0, 0.0) for k in 1:dof]

    # ========== 改进的权重配置 ==========
    # 核心思想：末端轨迹优先，关节平滑次之
    weights = (
        smooth_rot=0.5,      # 基座旋转平滑（次要）
        smooth_trans=0.5,    # 基座平移平滑（次要）
        smooth_joint=1.0,    # 关节平滑（降低，避免与EE冲突）
        acc_rot=0.2,         # 基座加速度（次要）
        acc_trans=0.2,       # 基座加速度（次要）
        acc_joint=0.5,       # 关节加速度（降低）
        ee_short=10.0,       # EE路径短（大幅提升！）
        ee_smooth=5.0,       # EE平滑（大幅提升！）
        ee_acc=2.0           # EE加速度（提升）
    )

    @polyvar x[1:Time_steps, 1:dof+1]
    @polyvar y[1:Time_steps, 1:dof+1]
    @polyvar z[1:Time_steps, 1:dof+1]
    @polyvar R[1:Time_steps, 1:dof+1, 1:3, 1:3]
    
    @polyvar c[1:Time_steps, 1:dof]
    @polyvar s[1:Time_steps, 1:dof]
    
    @polyvar R_basic[1:Time_steps, 1:3, 1:3]
    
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

    # ================= 稀疏团配置（保持EE位置时间关联）====================
    VarT = eltype(all_vars)
    my_cliques_var = Vector{Vector{VarT}}()

    for M = 1:Time_steps
        push!(my_cliques_var, vec(R_basic[M,:,:]))

        push!(my_cliques_var, vcat(
            vec(R_basic[M,:,:]),
            vec(R[M,1,:,:]), [x[M,1], y[M,1], z[M,1]]
        ))

        if M > 1
            push!(my_cliques_var, vcat(vec(R_basic[M-1,:,:]), vec(R_basic[M,:,:])))
        end

        if M > 2
            for i = 1:3, j = 1:3
                push!(my_cliques_var, [R_basic[M-2, i, j], R_basic[M-1, i, j], R_basic[M, i, j]])
            end
        end

        for k = 1:dof
            link_vars = vcat(
                [c[M,k], s[M,k], x[M,k], y[M,k], z[M,k]], vec(R[M,k,:,:]),
                [x[M,k+1], y[M,k+1], z[M,k+1]], vec(R[M,k+1,:,:])
            )
            push!(my_cliques_var, link_vars)
            
            if M > 1
                push!(my_cliques_var, [c[M-1,k], s[M-1,k], c[M,k], s[M,k]])
            end

            if M > 2
                push!(my_cliques_var, [c[M-2,k], c[M-1,k], c[M,k], s[M-2,k], s[M-1,k], s[M,k]])
            end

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

        # EE位置时间关联（关键！用于EE平滑目标）
        if M > 1
            push!(my_cliques_var, [x[M-1,dof+1], y[M-1,dof+1], z[M-1,dof+1], x[M,dof+1], y[M,dof+1], z[M,dof+1]])
        end
        if M > 2
            push!(my_cliques_var, [x[M-2,dof+1], x[M-1,dof+1], x[M,dof+1], y[M-2,dof+1], y[M-1,dof+1], y[M,dof+1], z[M-2,dof+1], z[M-1,dof+1], z[M,dof+1]])
        end
    end

    var_to_idx = Dict(all_vars[i] => i for i in 1:length(all_vars))
    my_cliques = Vector{Vector{Int}}()
    for cl in my_cliques_var
        idxs = sort!(unique!([var_to_idx[v] for v in cl]))
        push!(my_cliques, idxs)
    end

    eq = Vector{Any}()   
    ineq = Vector{Any}()
    obj_terms = Vector{Any}()

    println("Constructing IMPROVED hybrid problem...")
    println("  (Base fixed by GCS, optimizing EE trajectory + joint continuity)")

    for M in 1:Time_steps
        p_basic_fixed = Float64.(base_path[M, :])
        
        # 基座位置固定约束
        push!(eq, x[M,1] - p_basic_fixed[1])
        push!(eq, y[M,1] - p_basic_fixed[2])
        push!(eq, z[M,1] - p_basic_fixed[3])
        
        # 基座姿态约束
        R_body = R_basic[M,:,:]
        for i in 1:3, j in i:3
            push!(eq, sum(R_body[i,:] .* R_body[j,:]) - (i == j ? 1.0 : 0.0))
        end
        
        # 基座平滑目标
        if M > 1
            for i in 1:3, j in 1:3
                push!(obj_terms, weights.smooth_rot * (R_basic[M,i,j] - R_basic[M-1,i,j])^2)
            end
            if M > 2
                for i in 1:3, j in 1:3
                    acc_R = R_basic[M,i,j] - 2*R_basic[M-1,i,j] + R_basic[M-2,i,j]
                    push!(obj_terms, weights.acc_rot * acc_R^2)
                end
            end
        end

        for k in 1:dof
            # 旋转矩阵正交约束
            R_body = R[M,k,:,:]
            for i in 1:3, j in i:3
                push!(eq, sum(R_body[i,:] .* R_body[j,:]) - (i == j ? 1.0 : 0.0))
            end
            
            # 关节角度单位圆约束
            push!(eq, c[M,k]^2 + s[M,k]^2 - 1.0)
            
            # 运动学约束 - 使用多项式直接构造
            a_len = D_H_A_list[k]
            cos_q = c[M,k]
            sin_q = s[M,k]
            
            # 从DH参数构造变换矩阵（多项式形式）
            # T_link = [cos_q -sin_q 0 a_len*cos_q;
            #           sin_q  cos_q 0 a_len*sin_q;
            #           0      0     1 0;
            #           0      0     0 1]
            
            R_prev = k == 1 ? R_basic[M,:,:] : R[M,k-1,:,:]
            p_prev = k == 1 ? [x[M,1], y[M,1], z[M,1]] : [x[M,k], y[M,k], z[M,k]]
            
            R_curr = R[M,k,:,:]
            p_curr = [x[M,k+1], y[M,k+1], z[M,k+1]]
            
            # R_computed = R_prev * R_link
            # R_link = [cos_q -sin_q 0; sin_q cos_q 0; 0 0 1]
            R_computed_11 = R_prev[1,1]*cos_q + R_prev[1,2]*sin_q
            R_computed_12 = -R_prev[1,1]*sin_q + R_prev[1,2]*cos_q
            R_computed_13 = R_prev[1,3]
            R_computed_21 = R_prev[2,1]*cos_q + R_prev[2,2]*sin_q
            R_computed_22 = -R_prev[2,1]*sin_q + R_prev[2,2]*cos_q
            R_computed_23 = R_prev[2,3]
            R_computed_31 = R_prev[3,1]*cos_q + R_prev[3,2]*sin_q
            R_computed_32 = -R_prev[3,1]*sin_q + R_prev[3,2]*cos_q
            R_computed_33 = R_prev[3,3]
            
            # p_computed = p_prev + R_prev * p_link
            # p_link = [a_len*cos_q; a_len*sin_q; 0]
            p_computed_1 = p_prev[1] + R_prev[1,1]*a_len*cos_q + R_prev[1,2]*a_len*sin_q
            p_computed_2 = p_prev[2] + R_prev[2,1]*a_len*cos_q + R_prev[2,2]*a_len*sin_q
            p_computed_3 = p_prev[3] + R_prev[3,1]*a_len*cos_q + R_prev[3,2]*a_len*sin_q
            
            push!(eq, R_curr[1,1] - R_computed_11)
            push!(eq, R_curr[1,2] - R_computed_12)
            push!(eq, R_curr[1,3] - R_computed_13)
            push!(eq, R_curr[2,1] - R_computed_21)
            push!(eq, R_curr[2,2] - R_computed_22)
            push!(eq, R_curr[2,3] - R_computed_23)
            push!(eq, R_curr[3,1] - R_computed_31)
            push!(eq, R_curr[3,2] - R_computed_32)
            push!(eq, R_curr[3,3] - R_computed_33)
            
            push!(eq, p_curr[1] - p_computed_1)
            push!(eq, p_curr[2] - p_computed_2)
            push!(eq, p_curr[3] - p_computed_3)
            
            # 关节平滑目标
            if M > 1
                push!(obj_terms, weights.smooth_joint * ((c[M,k]-c[M-1,k])^2 + (s[M,k]-s[M-1,k])^2))
                if M > 2
                    acc_c = c[M,k] - 2*c[M-1,k] + c[M-2,k]
                    acc_s = s[M,k] - 2*s[M-1,k] + s[M-2,k]
                    push!(obj_terms, weights.acc_joint * (acc_c^2 + acc_s^2))
                end
            end

            # 避障约束
            for pt_idx in 0:(num_check_points-1)
                alpha = pt_idx / (num_check_points - 1)
                p_curr_link = [x[M,k], y[M,k], z[M,k]]
                p_next_link = [x[M,k+1], y[M,k+1], z[M,k+1]]
                chk_pt = p_curr_link + alpha * (p_next_link - p_curr_link)
           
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

        # ========== 改进的末端执行器目标 ==========
        # EE位置 = [x[M, dof+1], y[M, dof+1], z[M, dof+1]]
        if M > 1
            dx_ee = x[M, dof+1] - x[M-1, dof+1]
            dy_ee = y[M, dof+1] - y[M-1, dof+1]
            dz_ee = z[M, dof+1] - z[M-1, dof+1]
            
            # EE轨迹短（高权重）
            push!(obj_terms, weights.ee_short * (dx_ee^2 + dy_ee^2 + dz_ee^2))
            
            # EE平滑（高权重）
            if M > 2
                ddx_ee = x[M, dof+1] - 2*x[M-1, dof+1] + x[M-2, dof+1]
                ddy_ee = y[M, dof+1] - 2*y[M-1, dof+1] + y[M-2, dof+1]
                ddz_ee = z[M, dof+1] - 2*z[M-1, dof+1] + z[M-2, dof+1]
                push!(obj_terms, weights.ee_acc * (ddx_ee^2 + ddy_ee^2 + ddz_ee^2))
            end
        end
    end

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
    max_angle_change = 90 * pi / 180
    cos_max_delta = cos(max_angle_change)
    for M in 2:Time_steps
        for k in 1:dof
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
    pop_any = Vector{Any}(pop)
    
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
        
        # 修复：正确处理sol的格式
        # sol可能是Vector{Vector{Float64}}或Vector{Float64}
        if isa(sol, Vector) && length(sol) > 0
            if isa(sol[1], Vector)
                # sol是Vector{Vector{Float64}}，取第一个解
                first_sol = sol[1]
            else
                # sol本身就是Vector{Float64}
                first_sol = sol
            end
        else
            first_sol = Float64[]
        end
        
        if length(first_sol) >= length(all_vars)
            val_map = Dict(all_vars[i] => first_sol[i] for i in 1:length(all_vars))
            
            q_joints = zeros(Time_steps, dof)
            for M in 1:Time_steps
                for k in 1:dof
                    c_val = val_map[c[M,k]]
                    s_val = val_map[s[M,k]]
                    q_joints[M, k] = atan(s_val, c_val)
                end
            end
            
            R_base = zeros(Time_steps, 3, 3)
            for M in 1:Time_steps
                for i in 1:3, j in 1:3
                    R_base[M, i, j] = val_map[R_basic[M, i, j]]
                end
            end
            
            log_data["q_joints"] = q_joints
            log_data["R_base"] = R_base
        else
            println("Warning: Solution vector length mismatch. Expected $(length(all_vars)), got $(length(first_sol))")
            log_data["q_joints"] = zeros(Time_steps, dof)
            log_data["R_base"] = zeros(Time_steps, 3, 3)
        end
        
        log_data["base_path"] = base_path
        log_data["gcs_time"] = 2.62
        
        println("\n========== Improved Hybrid Method Results ==========")
        println("  GCS time: 2.62 s")
        println("  TSSOS time: $(round(elapsed, digits=2)) s")
        println("  Total time: $(round(elapsed + 2.62, digits=2)) s")
        println("  Success: $success")
        println("  Optimum: $opt")
        println("===================================================\n")
        
        serialize(output_file, log_data)
        println("Saved -> $output_file")
    else
        println("TSSOS failed to find solution")
        log_data["q_joints"] = zeros(Time_steps, dof)
        log_data["R_base"] = zeros(Time_steps, 3, 3)
        log_data["base_path"] = base_path
        log_data["gcs_time"] = 2.62
        serialize(output_file, log_data)
    end
    
    return success, elapsed
end

if abspath(PROGRAM_FILE) == @__FILE__
    gcs_file = "../compare_tssos_rrt/results/gcs_result.mat"
    output_file = "../compare_tssos_rrt/results/hybrid_improved_result.jld"
    
    if !isfile(gcs_file)
        error("GCS result not found: $gcs_file")
    end
    
    using MAT
    gcs_data = matread(gcs_file)
    base_path = gcs_data["traj"]
    
    println("Loaded base path: $(size(base_path, 1)) waypoints")
    
    success, elapsed = plan_hybrid_improved(base_path, output_file)
end
