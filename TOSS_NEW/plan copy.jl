using DynamicPolynomials
using TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP
using Statistics

# ==========================================
# 1. 辅助函数 (保持不变)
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
    ca, cos_alpha = cos(alpha), sin(alpha)
    return [ct    -st*ca   st*cos_alpha   a*ct;
            st     ct*ca  -ct*cos_alpha   a*st;
            0.0    cos_alpha       ca      d;
            0.0    0.0     0.0     1.0]
end

function add_SO3_cons!(eq, R)
    # 1. 正交归一
    push!(eq, R[1,1]^2 + R[2,1]^2 + R[3,1]^2 - 1.0)
    push!(eq, R[1,2]^2 + R[2,2]^2 + R[3,2]^2 - 1.0)
    push!(eq, R[1,3]^2 + R[2,3]^2 + R[3,3]^2 - 1.0)
    
    push!(eq, R[1,1]*R[1,2] + R[2,1]*R[2,2] + R[3,1]*R[3,2])
    push!(eq, R[1,1]*R[1,3] + R[2,1]*R[2,3] + R[3,1]*R[3,3])
    push!(eq, R[1,2]*R[1,3] + R[2,2]*R[2,3] + R[3,2]*R[3,3])
    
    # 2. 手性约束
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
# 2. 主逻辑函数
# ==========================================

function batch_test_fixed(Time)

    # --- 全局缩放因子 ---
    S = 0.1 
    dof = 3
    
    obstacles = [
            (center=[1*S, 0*S, 0*S], radius=0.5*S),
            (center=[1*S, 0*S, -1.3*S], radius=0.5*S),
            (center=[3*S, -0.5*S, -0.5*S], radius=0.5*S),
        ]
    num_obs = length(obstacles)
    
    basic_r = 0.35*S
    safe_margin = 1.1
    num_check_points = 3
    
    ub = [170, 120, 170] * pi / 180
    lb = [-170, -120, -170] * pi / 180
    d_theta_max = 20 * pi / 180 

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
        c_val, s_val = cos(theta_target[k]), sin(theta_target[k])
        Act = [c_val -s_val 0 0; s_val c_val 0 0; 0 0 1 0; 0 0 0 1]
        X_end_target = X_end_target * Act * T_list_num[k]
    end
    
    println("Goal Position (Scaled): ", round.(X_end_target[1:3, 4]'; digits=4))

    # ================= [核心修改 1] 变量定义 =================
    @polyvar R_basic[1:Time, 1:3, 1:3]
    @polyvar p_basic[1:Time, 1:3]
    @polyvar R[1:Time, 1:dof+1, 1:3, 1:3]
    @polyvar c[1:Time, 1:dof]
    @polyvar s[1:Time, 1:dof]
    @polyvar x[1:Time, 1:dof+1]
    @polyvar y[1:Time, 1:dof+1]
    @polyvar z[1:Time, 1:dof+1]

    # 新增：分离超平面变量 (为避障解耦维度)
    # - Plane_*    : 机械臂连杆 (按时刻/连杆/检查点/障碍) 的超平面
    # - BasePlane_*: 基座 (按时刻/障碍) 的超平面 (基座本身是单点, 无 check_point 维度)
    @polyvar Plane_A[1:Time, 1:dof, 1:num_check_points, 1:num_obs]
    @polyvar Plane_B[1:Time, 1:dof, 1:num_check_points, 1:num_obs]
    @polyvar Plane_C[1:Time, 1:dof, 1:num_check_points, 1:num_obs]
    @polyvar Plane_D[1:Time, 1:dof, 1:num_check_points, 1:num_obs]

    @polyvar BasePlane_A[1:Time, 1:num_obs]
    @polyvar BasePlane_B[1:Time, 1:num_obs]
    @polyvar BasePlane_C[1:Time, 1:num_obs]
    @polyvar BasePlane_D[1:Time, 1:num_obs]

    all_vars = vcat(
        vec(R_basic), vec(p_basic), vec(R), vec(c), vec(s), vec(x), vec(y), vec(z),
        vec(Plane_A), vec(Plane_B), vec(Plane_C), vec(Plane_D),
        vec(BasePlane_A), vec(BasePlane_B), vec(BasePlane_C), vec(BasePlane_D)
    )

    # ================= [核心修改 2] 手动配置稀疏团 (Cliques) =================
    VarT = eltype(all_vars)
    my_cliques_var = Vector{Vector{VarT}}()

    for M = 1:Time
        # 1. 基座局部变量团
        push!(my_cliques_var, vcat(vec(R_basic[M,:,:]), p_basic[M,:]))

        # 1.5 基座 -> 机械臂第 1 节耦合团 (覆盖 R[M,1,:,:] = make_SE3(R_basic[M], p_basic[M]) * T_base_offset)
        #     这一组耦合约束同时引用了 R_basic[M,:,:], p_basic[M,:], R[M,1,:,:], x/y/z[M,1]
        push!(my_cliques_var, vcat(
            vec(R_basic[M,:,:]), p_basic[M,:],
            vec(R[M,1,:,:]), [x[M,1], y[M,1], z[M,1]]
        ))

        # 1.6 基座避障 (分离超平面) 局部团: BasePlane_*[M, oi] + p_basic[M,:]
        for obs_idx in 1:num_obs
            push!(my_cliques_var, [
                BasePlane_A[M, obs_idx], BasePlane_B[M, obs_idx],
                BasePlane_C[M, obs_idx], BasePlane_D[M, obs_idx],
                p_basic[M, 1], p_basic[M, 2], p_basic[M, 3]
            ])
        end

        # 2. 相邻时间步马尔可夫平滑关联 (M-1, M)
        if M > 1
            push!(my_cliques_var, vcat(p_basic[M-1,:], p_basic[M,:], vec(R_basic[M-1,:,:]), vec(R_basic[M,:,:])))
        end

        # 2.5 三步基座加速度团 (M-2, M-1, M) 仅 p_basic 与 R_basic 各自独立分量, 拆得更细
        if M > 2
            # 基座位置加速度: 仅需在每个分量 i 上把 (M-2, M-1, M) 三个 p_basic[*, i] 拉到一起
            for i = 1:3
                push!(my_cliques_var, [p_basic[M-2, i], p_basic[M-1, i], p_basic[M, i]])
            end
            # 基座旋转加速度: 仅需在每个 (i,j) 元素上把 (M-2, M-1, M) 三个 R_basic[*, i, j] 拉到一起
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

            # 4. 超平面局部变量团 (将大避障约束分解为极小的局部块)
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
    end

    # 把每个 clique 转换成在 all_vars 中的索引 (TSSOS 要求 Vector{Vector{Int}})
    var_to_idx = Dict(all_vars[i] => i for i in 1:length(all_vars))
    my_cliques = Vector{Vector{Int}}()
    for cl in my_cliques_var
        idxs = sort!(unique!([var_to_idx[v] for v in cl]))
        push!(my_cliques, idxs)
    end
    # =====================================================================

    # --- 约束构建 ---
    eq = Vector{Any}()   
    ineq = Vector{Any}()
    obj_terms = Vector{Any}() 

    weights = (
        smooth_rot=2.0, smooth_trans=2.0, 
        joint=0.1, acc_trans=15.0, acc_rot=2.0, acc_joint=0.1    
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
        
        add_SO3_cons!(eq, R_basic[M,:,:])

        if M > 1
            dist_sq_pos = (p_basic[M,1] - p_basic[M-1,1])^2 + 
                          (p_basic[M,2] - p_basic[M-1,2])^2 + 
                          (p_basic[M,3] - p_basic[M-1,3])^2
            push!(ineq, max_step_pos_sq - dist_sq_pos)

            dist_sq_rot = sum((R_basic[M,:,:] - R_basic[M-1,:,:]).^2)
            push!(ineq, max_step_rot_sq - dist_sq_rot)
            
            for i in 1:3, j in 1:3
                push!(obj_terms, weights.smooth_rot * (R_basic[M,i,j] - R_basic[M-1,i,j])^2)
            end
            for i in 1:3
                push!(obj_terms, weights.smooth_trans * (p_basic[M,i] - p_basic[M-1,i])^2)
            end
        end

        if M > 2
            for i in 1:3
                acc_p = p_basic[M, i] - 2 * p_basic[M-1, i] + p_basic[M-2, i]
                push!(obj_terms, weights.acc_trans * acc_p^2)
            end
            for i in 1:3, j in 1:3
                acc_R = R_basic[M, i, j] - 2 * R_basic[M-1, i, j] + R_basic[M-2, i, j]
                push!(obj_terms, weights.acc_rot * acc_R^2)
            end
        end

        # 基座避障 (分离超平面式)
        # 与机械臂连杆的超平面写法一致, 但基座本身视作半径为 basic_r 的球,
        # 因此 R_safe 同时包含障碍球半径与基座球半径, 再乘 safe_margin。
        # 三连约束:
        #   1) ||(A,B,C)||^2 <= 1   (法向单位化的松弛上界, 与机械臂相同)
        #   2) A*p_base + B*p_base + C*p_base + D >= 0      (基座在超平面 +侧)
        #   3) -(A*c_obs + B*c_obs + C*c_obs + D) >= R_safe (障碍中心在 -侧, 距平面 >= R_safe)
        # 其中 R_safe = (obs.radius + basic_r) * safe_margin, 这样基座球与障碍球
        # 表面之间至少有 (safe_margin - 1) * (r_obs + basic_r) 的真实间隙。
        for (obs_idx, obs) in enumerate(obstacles)
            A = BasePlane_A[M, obs_idx]
            B = BasePlane_B[M, obs_idx]
            C = BasePlane_C[M, obs_idx]
            D = BasePlane_D[M, obs_idx]

            push!(ineq, 1.0 - (A^2 + B^2 + C^2))

            push!(ineq, A*p_basic[M,1] + B*p_basic[M,2] + C*p_basic[M,3] + D)

            R_safe_base = (obs.radius + basic_r) * safe_margin
            push!(ineq, -(A*obs.center[1] + B*obs.center[2] + C*obs.center[3] + D) - R_safe_base)
        end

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
                push!(obj_terms, weights.joint * ((s[M,k]-s[M-1,k])^2 + (c[M,k]-c[M-1,k])^2))
            end
            
            if M > 2
                acc_c = c[M, k] - 2 * c[M-1, k] + c[M-2, k]
                acc_s = s[M, k] - 2 * s[M-1, k] + s[M-2, k]
                push!(obj_terms, weights.acc_joint * (acc_c^2 + acc_s^2))
            end

            # ================= [核心修改 3] 分离超平面避障 =================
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
                     
                     # 超平面的法向量归一化 (此处为了松弛可行性放宽为 <= 1)
                     # 在多项式优化中 A^2+B^2+C^2=1 时常难以严格满足，改用上界约束结合分离方向即可
                     push!(ineq, 1.0 - (A^2 + B^2 + C^2))
                     
                     # 机器人处于超平面的一侧
                     push!(ineq, A*chk_pt[1] + B*chk_pt[2] + C*chk_pt[3] + D)
                     
                     # 障碍物处于超平面的另一侧，且距离大于安全距离
                     R_safe = obs.radius * safe_margin
                     push!(ineq, -(A*obs.center[1] + B*obs.center[2] + C*obs.center[3] + D) - R_safe)
                 end
            end
            # =================================================================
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
    
    solve_order = 2
    println("Using Solve Order: $solve_order")
    
    time_start = time()
    
    # ================= [核心修改 4] 禁用CS全局搜索，注入人工先验 =================
    opt, sol, data = cs_tssos(pop_solver, all_vars, solve_order; 
                              numeq=length(eq_clean), 
                              mosek_setting=settings, 
                              CS=false,              # 禁用全局变量级图论搜索
                              cliques=my_cliques,    # 注入纯手工精调的物理稀疏网络
                              TS="MD",               # 保留项级最小度弦扩展
                              solution=true, 
                              QUIET=false)
    # =============================================================================

    elapsed = time() - time_start

    # --- 5. 结果处理 ---
    # 说明:
    # TSSOS 可能出现 data.flag != 1 但依然成功提取了可用解 (终端会打印
    # "Successfully extracted one globally optimal solution.")。
    # 因此成功判定优先看解向量是否可用，flag 仅作为辅助信息记录。
    has_solution = false
    if sol !== nothing
        if isa(sol, AbstractVector)
            has_solution = length(sol) >= length(all_vars)
        elseif isa(sol, AbstractMatrix)
            has_solution = size(sol, 1) >= length(all_vars) || size(sol, 2) >= length(all_vars)
        else
            has_solution = !isempty(sol)
        end
    end
    is_success = has_solution
    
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

    # 为可视化脚本提供稳定字段:
    # 无论求解是否成功，都保证 p_base / q_joints / R_base 存在
    # 失败时用 NaN 占位，避免 MAT 缺字段导致可视化直接报错。
    result_log["p_base"] = fill(NaN, Time, 3)
    result_log["q_joints"] = fill(NaN, Time, dof)
    result_log["R_base"] = fill(NaN, Time, 3, 3)

    if is_success
        println("\n" * "="^30 * " RESULT VERIFICATION " * "="^30)
        first_sol = sol
        if isa(sol, AbstractMatrix)
            # 若返回多个候选解，取第一列作为一组可视化解
            if size(sol, 1) >= length(all_vars)
                first_sol = sol[:, 1]
            else
                first_sol = sol[1, :]
            end
        end
        val_map = Dict(all_vars[i] => first_sol[i] for i in 1:length(all_vars))
        
        p_traj = zeros(Time, 3)
        q_traj = zeros(Time, dof)
        R_traj = zeros(Time, 3, 3)
        joint_nodes = zeros(Time, dof + 1, 3)

        for t=1:Time
            for i=1:3; p_traj[t,i] = val_map[p_basic[t,i]]; end
            for k=1:dof
                ck = val_map[c[t,k]]
                sk = val_map[s[t,k]]
                q_traj[t,k] = atan(sk, ck)
            end
            for i=1:3, j=1:3; R_traj[t,i,j] = val_map[R_basic[t,i,j]]; end
            for k=1:(dof+1)
                joint_nodes[t, k, 1] = val_map[x[t, k]]
                joint_nodes[t, k, 2] = val_map[y[t, k]]
                joint_nodes[t, k, 3] = val_map[z[t, k]]
            end
        end

        pos_target_scaled = X_end_target[1:3, 4]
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

        # 解后碰撞复检:
        # 1) 对每个离散时刻进行几何距离检查
        # 2) 对相邻时刻做线性插值，尽量捕捉帧间穿障
        # 与建模约束保持一致:
        # - 基座按半径 basic_r 的球体处理，安全距离 (obs.radius + basic_r) * safe_margin
        # - 连杆按中心线采样点处理，安全距离 obs.radius * safe_margin
        verify_seg_points = 11
        verify_time_interp = 5
        worst_margin = Inf
        collision_count = 0
        collision_records = Vector{Tuple{Int, String, Int, Int, Float64}}()

        function check_frame_collision!(
            frame_nodes,
            frame_base,
            frame_id,
            frame_tag,
            obstacles,
            basic_r,
            safe_margin,
            verify_seg_points,
            collision_records
        )
            local_worst = Inf
            local_count = 0
            for (obs_idx, obs) in enumerate(obstacles)
                # 基座球-障碍球
                d_base = norm(frame_base .- obs.center)
                req_base = (obs.radius + basic_r) * safe_margin
                margin_base = d_base - req_base
                local_worst = min(local_worst, margin_base)
                if margin_base < 0
                    local_count += 1
                    push!(collision_records, (frame_id, frame_tag, 0, obs_idx, margin_base))
                end

                # 连杆中心线采样点-障碍球
                req_link = obs.radius * safe_margin
                for k = 1:(size(frame_nodes, 1)-1)
                    p0 = frame_nodes[k, :]
                    p1 = frame_nodes[k+1, :]
                    for sidx = 0:(verify_seg_points-1)
                        α = sidx / (verify_seg_points - 1)
                        p = p0 .+ α .* (p1 .- p0)
                        d = norm(p .- obs.center)
                        margin = d - req_link
                        local_worst = min(local_worst, margin)
                        if margin < 0
                            local_count += 1
                            push!(collision_records, (frame_id, frame_tag, k, obs_idx, margin))
                        end
                    end
                end
            end
            return local_worst, local_count
        end

        for t = 1:Time
            frame_nodes = joint_nodes[t, :, :]
            frame_base = p_traj[t, :]
            w, cnum = check_frame_collision!(
                frame_nodes, frame_base, t, "node",
                obstacles, basic_r, safe_margin, verify_seg_points, collision_records
            )
            worst_margin = min(worst_margin, w)
            collision_count += cnum
        end

        for t = 1:(Time-1)
            for itp = 1:verify_time_interp
                β = itp / (verify_time_interp + 1)
                frame_nodes = (1.0 - β) .* joint_nodes[t, :, :] .+ β .* joint_nodes[t+1, :, :]
                frame_base = (1.0 - β) .* p_traj[t, :] .+ β .* p_traj[t+1, :]
                w, cnum = check_frame_collision!(
                    frame_nodes, frame_base, t, "interp",
                    obstacles, basic_r, safe_margin, verify_seg_points, collision_records
                )
                worst_margin = min(worst_margin, w)
                collision_count += cnum
            end
        end

        collision_free = collision_count == 0
        println("\nPost-solve collision recheck:")
        @printf("  collision_free = %s\n", string(collision_free))
        @printf("  worst_clearance_margin = %.6e (scaled units)\n", worst_margin)
        if !collision_free
            println("  collision samples found: $collision_count")
            show_n = min(length(collision_records), 10)
            println("  first $show_n collision records: (time, tag, link, obs, margin)")
            for i in 1:show_n
                println("    ", collision_records[i])
            end
        end

        result_log["p_base"] = p_traj ./ S
        result_log["q_joints"] = q_traj
        result_log["R_base"] = R_traj
        result_log["sol"] = first_sol
        result_log["joint_nodes"] = joint_nodes ./ S
        result_log["collision_free"] = collision_free
        result_log["collision_count"] = collision_count
        result_log["worst_clearance_margin_scaled"] = worst_margin
        result_log["collision_records"] = collision_records
        
        println("Optimization Success! (flag=$(data.flag), has_solution=$(has_solution))")
    else
        println("Optimization Failed or Infeasible. (flag=$(data.flag), has_solution=$(has_solution))")
    end
    println("="^50)
    return result_log
end

# ==========================================
# 3. 运行脚本
# ==========================================

log_data = batch_test_fixed(8)
file_name = "log_plan_1.mat"
matwrite(file_name, log_data)