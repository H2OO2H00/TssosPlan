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

function add_SO3_cons!(eq, R)
    # 正交性约束 R^T * R = I
    push!(eq, R[1,1]^2 + R[2,1]^2 + R[3,1]^2 - 1.0)
    push!(eq, R[1,2]^2 + R[2,2]^2 + R[3,2]^2 - 1.0)
    push!(eq, R[1,3]^2 + R[2,3]^2 + R[3,3]^2 - 1.0)
    
    push!(eq, R[1,1]*R[1,2] + R[2,1]*R[2,2] + R[3,1]*R[3,2])
    push!(eq, R[1,1]*R[1,3] + R[2,1]*R[2,3] + R[3,1]*R[3,3])
    push!(eq, R[1,2]*R[1,3] + R[2,2]*R[2,3] + R[3,2]*R[3,3])
    
    # 手性约束 (Cross Product)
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
    ca, sa = cos(alpha), sin(alpha)
    return [ct    -st*ca   st*sa   a*ct;
            st     ct*ca  -ct*sa   a*st;
            0.0    sa      ca      d;
            0.0    0.0     0.0     1.0]
end

# ==========================================
# 2. 主逻辑函数 (Batch Test)
# ==========================================

function batch_test( Time)



    # --- 关键修改：全局缩放因子 S ---
    # 将所有长度单位缩小 10 倍，使变量范围控制在 [-1, 1] 左右
    # 这对 SOS 求解器的数值稳定性至关重要
    S = 0.1 
    dof = 3
    obstacles = [
            (center=[1*S, 0*S, 0*S], radius=0.5*S) 
            (center=[2*S, -0.8*S, -1.5*S], radius=0.5*S) 
            (center=[-0.2*S, -0.5*S, 0.2*S], radius=0.25*S) 
        ]
    basic_r = 0.35*S
    safe_margin = 1.1
    num_check_points = 3
    ub = [170, 120, 170] * pi / 180
    lb = [-170, -120, -170] * pi / 180
    d_theta_max = 20 * pi / 180 

    # --- [新增] 步长限制参数 (Scaled units) ---
    # 0.05 (Scaled) 对应真实世界 0.5m
    max_step_pos_sq = 0.4*S^2 
    # 旋转矩阵变化量限制 (Frobenius norm squared)
    # 0.2^2 约等于允许 10-15 度左右的转动
    max_step_rot_sq =0.2^2 


    # DH 参数缩放
    D_H_A_list     = fill(0.5 * S, dof)
    D_H_Alpha_list = fill(0.0, dof)
    D_H_D_list     = fill(0.0, dof) # 如果这里有值，也要 * S
    D_H_theta_list = fill(0.0, dof)
    
    T_list_num = [dhTransform(D_H_A_list[k], D_H_Alpha_list[k], D_H_D_list[k], D_H_theta_list[k]) for k in 1:dof]

    # 基座和目标位置缩放
    # 原始: [0.5; 0.3; 5.0] -> 缩放后: [0.05; 0.03; 0.5]
    R_start_val = [0.0 0.0 1.0; 
               0.0 1.0 0.0; 
              -1.0 0.0 0.0]
    X_base_0 = [R_start_val ([-0.5; 0.0; 0.0] .* S); 0 0 0 1] 
    T_base_offset = [Matrix(1.0I, 3, 3) ([0.5; 0.0; 0.0] .* S); 0 0 0 1]

    #开始关节角
    theta_start_vals = [0.0, 0.0, 0.0]#* pi / 180
    #目标关节角
    theta_target = [-0.5, 0.5, 1.0] #* pi / 180

    
    X_base_target_num = [rotx_num(0.0) ([2.0; 0.0; 0.0] .* S); 0 0 0 1]
    X_0_target = X_base_target_num * T_base_offset
    X_end_target = copy(X_0_target)
    for k = 1:dof
        c, s = cos(theta_target[k]), sin(theta_target[k])
        Act = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1]
        X_end_target = X_end_target * Act * T_list_num[k]
    end
    
    # 打印目标位置（注意这是缩放后的）
    println("Goal Position (Scaled): ", round.(X_end_target[1:3, 4]'; digits=4))
    println("Goal Position (Real):   ", round.(X_end_target[1:3, 4]' ./ S; digits=4))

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
            smooth_rot=0.1, 
            smooth_trans=0.01, 
            joint=0.5,
            acc_trans=0.01,  # 基座平移加速度权重
            acc_rot=0.2,    # 基座旋转加速度权重
            acc_joint=1    # 关节角加速度权重
        )
    # 初始状态
    for i in 1:3, j in 1:3
        push!(eq, R_basic[1, i, j] - X_base_0[i, j])
    end
    for i in 1:3
        push!(eq, p_basic[1, i] - X_base_0[i, 4])
    end
    for k = 1:dof
        # c[1,k] = cos(q_start_k)
        push!(eq, c[1, k] - cos(theta_start_vals[k]))
        # s[1,k] = sin(q_start_k)
        push!(eq, s[1, k] - sin(theta_start_vals[k]))
    end


    world_bound_sq = (5.0 * S)^2  # 假设活动范围是 5米
        for M = 1:Time
            # 限制 x, y, z 都在范围内: R^2 - p^2 >= 0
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
        
        # 显式添加 R[1] 的边界约束
        for r_i in 1:3, r_j in 1:3
             push!(ineq, 1.0 - R[M,1,r_i,r_j]^2)
        end
        add_SO3_cons!(eq, R_basic[M,:,:])
        if M > 1
            # 1. 基座位置平滑约束 (Step Limit)
            # |p[M] - p[M-1]|^2 <= max_step_pos_sq
            dist_sq_pos = (p_basic[M,1] - p_basic[M-1,1])^2 + 
                          (p_basic[M,2] - p_basic[M-1,2])^2 + 
                          (p_basic[M,3] - p_basic[M-1,3])^2
            push!(ineq, max_step_pos_sq - dist_sq_pos)

            # 2. 基座旋转平滑约束 (Rotation Step Limit)
            # sum((R[M] - R[M-1])^2) <= max_step_rot_sq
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
            # 1. 基座位置加速度: (p[t] - 2p[t-1] + p[t-2])^2
            for i in 1:3
                acc_p = p_basic[M, i] - 2 * p_basic[M-1, i] + p_basic[M-2, i]
                push!(obj_terms, weights.acc_trans * acc_p^2)
            end

            # 2. 基座旋转加速度 (Frobenius norm proxy): (R[t] - 2R[t-1] + R[t-2])^2
            for i in 1:3, j in 1:3
                acc_R = R_basic[M, i, j] - 2 * R_basic[M-1, i, j] + R_basic[M-2, i, j]
                push!(obj_terms, weights.acc_rot * acc_R^2)
            end
        end




            p_curr_base = [p_basic[M,1], p_basic[M,2], p_basic[M,3]]

            for obs in obstacles
                # 1. 计算距离平方: ||p_base - obs_center||^2
                dist_sq = (p_curr_base[1]-obs.center[1])^2 + (p_curr_base[2]-obs.center[2])^2 + (p_curr_base[3]-obs.center[3])^2
                
                # 2. 设定阈值: (障碍物半径 + 机器人包围半径)^2
                # basic_r 建议设为基座对角线长度的一半，以防棱角碰撞
                min_dist_sq = ((obs.radius + basic_r) * safe_margin)^2
                
                # 3. 添加不等式约束: dist_sq >= min_dist_sq
                push!(ineq, 100 * (dist_sq - min_dist_sq))
            end

        for k = 1:dof
            push!(eq, c[M,k]^2 + s[M,k]^2 - 1.0)
            
            # --- 关键修改：添加边界约束 (Bounding Box) ---
            # 1. 关节角范围
            push!(ineq, 1.0 - c[M,k]^2)
            push!(ineq, 1.0 - s[M,k]^2)
            
            # 2. 旋转矩阵范围 (仅对自己 k 添加，减少冗余)
            for r_i in 1:3, r_j in 1:3
                push!(ineq, 1.0 - R[M,k+1,r_i,r_j]^2)
            end
            # ----------------------------------------

            X_k = make_SE3(R[M,k,:,:], x[M,k], y[M,k], z[M,k])
            X_kp1 = make_SE3(R[M,k+1,:,:], x[M,k+1], y[M,k+1], z[M,k+1])
            Act = Joint2SE3(c[M,k], s[M,k], 0, 0, 0)
            
            RHS = X_k * Act * T_list_num[k]
            add_SE3_tran_cons!(eq, X_kp1, RHS)
            add_SO3_cons!(eq, R[M,k+1,:,:])

            mid_val = (ub[k] + lb[k]) / 2
            range_val = (ub[k] - lb[k]) / 2
            push!(ineq, c[M,k] * cos(mid_val) + s[M,k] * sin(mid_val) - cos(range_val))

            #push!(obj_terms, (1 - c[M,k])^2 + s[M,k]^2) # 偏好 0 度

            if M > 1
                push!(ineq, c[M,k]*c[M-1,k] + s[M,k]*s[M-1,k] - cos(d_theta_max))
                push!(obj_terms, weights.joint * ((s[M,k]-s[M-1,k])^2 + (c[M,k]-c[M-1,k])^2))
            end
            # ==========================================
            # [修改 3] 关节加速度代价 (Time > 2)
            # ==========================================
            if M > 2
                # 惩罚关节角变化的二阶差分
                # 由于使用的是 sin/cos，我们在单位圆所在的欧几里得空间上定义“加速度”
                # acc_vec = [c[t], s[t]] - 2*[c[t-1], s[t-1]] + [c[t-2], s[t-2]]
                acc_c = c[M, k] - 2 * c[M-1, k] + c[M-2, k]
                acc_s = s[M, k] - 2 * s[M-1, k] + s[M-2, k]
                
                push!(obj_terms, weights.acc_joint * (acc_c^2 + acc_s^2))
            end
            # 避障 (坐标已缩放)
             for pt_idx in 0:(num_check_points-1)
                 alpha = pt_idx / (num_check_points - 1)
                 p_curr = [x[M,k], y[M,k], z[M,k]]
                 p_next = [x[M,k+1], y[M,k+1], z[M,k+1]]
                 chk_pt = p_curr + alpha * (p_next - p_curr)
            
                 for obs in obstacles
                     dist_sq = (chk_pt[1]-obs.center[1])^2 + (chk_pt[2]-obs.center[2])^2 + (chk_pt[3]-obs.center[3])^2
                     min_dist_sq = (obs.radius * safe_margin)^2
                     push!(ineq, 1000*(dist_sq - min_dist_sq))
                 end
             end
        end
    end

    # 终点约束
    # 1. 基座位置约束 (Position)
    push!(eq, p_basic[Time, 1] - X_base_target_num[1, 4])
    push!(eq, p_basic[Time, 2] - X_base_target_num[2, 4])
    push!(eq, p_basic[Time, 3] - X_base_target_num[3, 4])

    # 2. 基座旋转约束 (Rotation Matrix)
    for i in 1:3, j in 1:3
        push!(eq, R_basic[Time, i, j] - X_base_target_num[i, j])
    end



    # 3. 末端执行器约束 
    for i in 1:3, j in 1:3
        push!(eq, R[Time, dof+1, i, j] - X_end_target[i, j])
    end
    push!(eq, x[Time, dof+1] - X_end_target[1, 4])
    push!(eq, y[Time, dof+1] - X_end_target[2, 4])
    push!(eq, z[Time, dof+1] - X_end_target[3, 4])

    # --- 4. 求解 ---
    println("Constructing optimization problem...")
    
    obj_func = 0.0
    for t in obj_terms
        obj_func += t
    end
    
    println("Cleaning polynomials...")
    obj_func_clean = clean_poly(obj_func)
    
    eq_clean = []
    for p in eq
        cp = clean_poly(p)
        if isa(cp, Number) && abs(cp) < 1e-8
            continue
        end
        push!(eq_clean, cp)
    end

    ineq_clean = []
    for p in ineq
        cp = clean_poly(p)
        if isa(cp, Number) && cp >= -1e-8 
            continue
        end
        push!(ineq_clean, cp)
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
    
    # 使用略微放宽的容差，配合缩放后的变量
    settings = mosek_para(1.0e-5, 1.0e-10, 1.0e-10, -1, 0)
    solve_order = 3
    
    time_start = time()
    opt, sol, data = cs_tssos_first(pop_solver, all_vars, solve_order; 
                                    numeq=length(eq_clean), 
                                    mosek_setting=settings, 
                                    CS="NC", 
                                    TS="MD", 
                                    solution=true, 
                                    QUIET=false)
    elapsed = time() - time_start

    # --- 5. 结果处理 ---
    is_success = (data.flag == 1) && (sol !== nothing) && (!isempty(sol))

    # [修改开始] 更新 result_log 定义，保存关键的几何信息
    result_log = Dict{String, Any}(
        "dof" => dof,
        "Time" => Time,
        "success" => is_success,
        "elapsed" => elapsed,
        "obj_val" => opt,
        "S" => S,  # 保存缩放因子，MATLAB 就不需要硬编码了
        "X_base_start" => X_base_0,       # 初始基座位置 (Scaled)
        "X_end_target" => X_end_target,   # 目标末端位姿 (Scaled)
        "theta_target" => theta_target,   # 目标关节角 (用于画出目标构型的影子，可选)
        "obstacles" => obstacles            # <--- [新增] 保存障碍物信息
    )
    # [修改结束]
if sol !== nothing && !isempty(sol)
        println("\n" * "="^30 * " RESULT VERIFICATION " * "="^30)
        first_sol = sol
        
        # 1. 构建变量映射字典
        val_map = Dict(all_vars[i] => first_sol[i] for i in 1:length(all_vars))
        
        # 2. 提取基座在最后时刻的位姿 (Computed Base Pose)
        R_base_computed = zeros(3,3)
        p_base_computed = zeros(3)
        for i=1:3, j=1:3; R_base_computed[i,j] = val_map[R_basic[Time,i,j]]; end
        for i=1:3; p_base_computed[i] = val_map[p_basic[Time,i]]; end

        
        # Step A: 构造基座矩阵
        T_curr = make_SE3(R_base_computed, p_base_computed...) * T_base_offset
        
        # Step B: 逐个连杆累乘
        for k = 1:dof
            c_k = val_map[c[Time, k]]
            s_k = val_map[s[Time, k]]
            
            # 关节变换矩阵
            Act = Joint2SE3(c_k, s_k, 0, 0, 0)
            
            # 链式法则：T_curr = T_curr * Act * T_link
            T_curr = T_curr * Act * T_list_num[k]
        end
        
        X_end_computed = T_curr # 这是计算出的末端位姿 (Scaled)

        # 4. 打印对比结果
        println("\n--- Position Comparison (Scaled) ---")
        pos_target_scaled = X_end_target[1:3, 4]
        pos_comput_scaled = X_end_computed[1:3, 4]
        @printf("Target:   [%.6f, %.6f, %.6f]\n", pos_target_scaled...)
        @printf("Computed: [%.6f, %.6f, %.6f]\n", pos_comput_scaled...)
        @printf("Error:    %.6e\n", norm(pos_target_scaled - pos_comput_scaled))

        println("\n--- Position Comparison (Real World / Unscaled) ---")
        pos_target_real = pos_target_scaled ./ S
        pos_comput_real = pos_comput_scaled ./ S
        @printf("Target:   [%.6f, %.6f, %.6f]\n", pos_target_real...)
        @printf("Computed: [%.6f, %.6f, %.6f]\n", pos_comput_real...)
        err_real = norm(pos_target_real - pos_comput_real)
        @printf("Error:    %.6e (meters)\n", err_real)
        
        println("\n--- Orientation Comparison (Frobenius Norm) ---")
        rot_target = X_end_target[1:3, 1:3]
        rot_comput = X_end_computed[1:3, 1:3]
        err_rot = norm(rot_target - rot_comput)
        @printf("Rotation Error: %.6e\n", err_rot)


        val_map = Dict(all_vars[i] => first_sol[i] for i in 1:length(all_vars))
        
        # 2. 提取完整轨迹 (新增部分!)
        p_traj = zeros(Time, 3)
        q_traj = zeros(Time, dof)
        R_traj = zeros(Time, 3, 3)

        for t=1:Time
            # 提取基座位置
            for i=1:3
                p_traj[t,i] = val_map[p_basic[t,i]]

            end
            
            # 提取关节角度 (从 sin/cos 恢复)
            for k=1:dof
                ck = val_map[c[t,k]]
                sk = val_map[s[t,k]]
                q_traj[t,k] = atan(sk, ck)
            end
            # 3. [新增] 提取基座旋转矩阵
            for i=1:3, j=1:3
                R_traj[t,i,j] = val_map[R_basic[t,i,j]]
            end
        end







        # ==========================================================
        # [新增] 基座避障严格验证打印 (Base Obstacle Verification)
        # ==========================================================
        println("\n" * "-"^30 * " OBSTACLE AVOIDANCE CHECK " * "-"^30)
        println("Safety Threshold = (ObsRadius + BaseRadius) * Margin")
        println("All units are in SCALED values (Solver Space)\n")

        for t = 1:Time
            # 获取当前时刻基座位置 (Scaled)
            p_curr = p_traj[t, :]
            
            for (obs_idx, obs) in enumerate(obstacles)
                # 1. 计算实际距离 (Center to Center)
                dist_val = norm(p_curr - obs.center)
                
                # 2. 计算理论最小安全距离
                # 必须与构建约束时的逻辑保持一致: ((r_obs + r_base) * margin)
                limit_val = (obs.radius + basic_r) * safe_margin
                
                # 3. 判断是否安全 (允许 1e-6 的数值误差)
                is_safe = dist_val >= (limit_val - 1e-6)
                
                # 4. 格式化输出
                status_str = is_safe ? "SAFE " : "FAIL!"
                diff_val = dist_val - limit_val
                
                @printf("T=%02d | Obs=%d | Dist: %.5f | Limit: %.5f | Margin: %+.5f | %s\n", 
                        t, obs_idx, dist_val, limit_val, diff_val, status_str)
            end
        end
        println("-"^80)







        # 3. 还原真实尺度
        p_traj_real = p_traj ./ S

        # 5. 保存所有必要数据到 result_log
        # 注意：这里我们把 p_base 和 q_joints 塞进去
        result_log["p_base"] = p_traj_real  # MATLAB 需要这个
        result_log["q_joints"] = q_traj     # MATLAB 需要这个   
        result_log["R_base"] = R_traj  # <--- [新增] 保存 R 矩阵
        result_log["sol"] = first_sol
        result_log["obstacles"] = obstacles
        result_log["S"] = S
        
        println("="^80)
    else
        println("Optimization Failed. No solution found.")
    end
    println("="^50)
    return result_log
end

# ==========================================
# 3. 运行脚本
# ==========================================



log = batch_test( 14)
file_name = "log_sanity_3_12.mat"
matwrite(file_name, log)
