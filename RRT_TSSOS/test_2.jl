using DynamicPolynomials
using TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP
using Statistics
# 必须安装: import Pkg; Pkg.add("Interpolations")
using Interpolations 

# ==========================================
# 1. 数学辅助函数 (Math Helpers)
# ==========================================

# 多项式系数清理，防止 1e-18 这种噪声导致的数值问题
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

# 矩阵数值清洗
function snap_matrix(M, tol=1e-10)
    return map(x -> abs(x) < tol ? 0.0 : x, M)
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

# 标准 DH 矩阵 (含数值清洗)
function dhTransform(a, alpha, d, theta)
    ct, st = cos(theta), sin(theta)
    ca, sa = cos(alpha), sin(alpha)
    M = [ct    -st*ca   st*sa   a*ct;
         st     ct*ca  -ct*sa   a*st;
         0.0    sa      ca      d;
         0.0    0.0     0.0     1.0]
    return snap_matrix(M)
end

# 欧拉角转旋转矩阵 (Z-Y-X 顺序, 匹配 MATLAB eul2rotm)
function rpy2rot(r, p, y)
    cx = cos(r); sx = sin(r)
    cy = cos(p); sy = sin(p)
    cz = cos(y); sz = sin(y)
    Rx = [1 0 0; 0 cx -sx; 0 sx cx]
    Ry = [cy 0 sy; 0 1 0; -sy 0 cy]
    Rz = [cz -sz 0; sz cz 0; 0 0 1]
    return snap_matrix(Rz * Ry * Rx)
end

# SO(3) 约束: 正交性 + 手性(Det=1)
function add_SO3_cons!(eq, R)
    # 列向量单位模长
    push!(eq, R[1,1]^2 + R[2,1]^2 + R[3,1]^2 - 1.0)
    push!(eq, R[1,2]^2 + R[2,2]^2 + R[3,2]^2 - 1.0)
    push!(eq, R[1,3]^2 + R[2,3]^2 + R[3,3]^2 - 1.0)
    # 列向量正交
    push!(eq, R[1,1]*R[1,2] + R[2,1]*R[2,2] + R[3,1]*R[3,2])
    push!(eq, R[1,1]*R[1,3] + R[2,1]*R[2,3] + R[3,1]*R[3,3])
    push!(eq, R[1,2]*R[1,3] + R[2,2]*R[2,3] + R[3,2]*R[3,3])
    # 手性 (防止镜像)
    cp = cross_product(R[:,1], R[:,2])
    push!(eq, cp[1] - R[1,3])
    push!(eq, cp[2] - R[2,3])
    push!(eq, cp[3] - R[3,3])
end

# SE(3) 传递约束
function add_SE3_tran_cons!(eq, T_left, T_right)
    for i in 1:3, j in 1:4
        push!(eq, T_left[i,j] - T_right[i,j])
    end
end

# 路径重采样 (Interpolation)
function resample_rrt_path(rrt_path_raw, target_steps)
    n_points, dim = size(rrt_path_raw)
    dists = [0.0]
    for i in 2:n_points
        d = norm(rrt_path_raw[i, 1:3] - rrt_path_raw[i-1, 1:3])
        if d < 1e-6; d = 1e-6; end # 防止重复点
        push!(dists, dists[end] + d)
    end
    total_dist = dists[end]
    if total_dist < 1e-6
        return repeat(rrt_path_raw[1:1,:], target_steps)
    end
    
    t_raw = dists ./ total_dist
    t_new = range(0, 1, length=target_steps)
    
    resampled = zeros(target_steps, dim)
    for k in 1:dim
        itp = LinearInterpolation(t_raw, rrt_path_raw[:, k])
        resampled[:, k] = itp.(t_new)
    end
    return resampled
end

# ==========================================
# 2. 核心规划求解器
# ==========================================

function solve_trajectory(Time=20)
    mat_filename = "./RRT_TSSOS/rrt_path_for_julia.mat"
    println("="^60)
    println("1. Loading Data from: $mat_filename")
    
    if !isfile(mat_filename)
        error("File not found! Please run MATLAB RRT script first.")
    end
    
    vars = matread(mat_filename)
    
    # --- 数据读取与兼容 ---
    if haskey(vars, "rrt_path"); path_raw = vars["rrt_path"];
    elseif haskey(vars, "FinalPath"); path_raw = vars["FinalPath"];
    else; error("Missing 'rrt_path' in .mat file"); end
    
    if haskey(vars, "obs_info"); obs_raw = vars["obs_info"];
    elseif haskey(vars, "obstacles"); obs_raw = vars["obstacles"];
    else; error("Missing 'obs_info' in .mat file"); end

    link_lengths = haskey(vars, "link_len") ? vec(vars["link_len"]) : [0.5, 0.5, 0.5]
    base_dim = haskey(vars, "sys_dim") ? vec(vars["sys_dim"]) : [0.5, 0.4, 0.3]

    # --- 预处理 ---
    # 全局缩放因子 S
    S = 0.1 
    dof = length(link_lengths)
    
    # 重采样 RRT 路径
    rrt_ref = resample_rrt_path(path_raw, Time)
    println("   RRT Path Resampled: $(size(path_raw,1)) -> $Time steps")
    
    # 提取起点和终点 (Scaled)
    start_pos = rrt_ref[1, 1:3] .* S
    start_rot = rpy2rot(rrt_ref[1, 4:6]...)
    start_q   = rrt_ref[1, 7:9]
    
    target_pos = rrt_ref[end, 1:3] .* S
    target_rot = rpy2rot(rrt_ref[end, 4:6]...)
    target_q   = rrt_ref[end, 7:9]

    # 构建障碍物列表 (Scaled)
    obstacles = []
    for i in 1:size(obs_raw, 1)
        # 兼容 [x,y,z,r] 或 [x,y,z,w,h,d]
        if length(obs_raw[i,:]) == 4 || size(obs_raw, 2) == 4
            c = obs_raw[i, 1:3] .* S
            r = obs_raw[i, 4] * S
            push!(obstacles, (center=c, radius=r))
        else
            # 默认为球体 fallback
            c = obs_raw[i, 1:3] .* S
            r = 0.5 * S # default
            push!(obstacles, (center=c, radius=r))
        end
    end
    
    # 基座包围球半径
    base_r = (norm(base_dim) / 2.0) * S
    safe_margin = 1.05
    num_chk = 3

    # --- 运动学参数配置 (Z-Y-Y) ---
    # [关键] 必须与 MATLAB 的 eul2rotm 逻辑匹配
    # Link 1: Z -> Y (alpha = pi/2)
    # Link 2: Y -> Y (alpha = 0)
    # Link 3: Y -> End (alpha = 0)
    D_H_A     = link_lengths .* S
    D_H_Alpha = [pi/2, 0.0, 0.0] 
    D_H_D     = fill(0.0, dof)
    D_H_Th    = fill(0.0, dof)
    
    T_links = [dhTransform(D_H_A[k], D_H_Alpha[k], D_H_D[k], D_H_Th[k]) for k in 1:dof]
    
    # 基座 Offset (Base Center -> Joint 1)
    # 假设 Joint 1 位于基座 X 正方向边缘
    T_base_offset = [Matrix(1.0I, 3, 3) [(base_dim[1]/2.0)*S; 0; 0]; 0 0 0 1]

    # --- 2. 变量定义 ---
    @polyvar R_basic[1:Time, 1:3, 1:3]
    @polyvar p_basic[1:Time, 1:3]
    @polyvar R[1:Time, 1:dof+1, 1:3, 1:3]
    @polyvar c[1:Time, 1:dof]
    @polyvar s[1:Time, 1:dof]
    @polyvar x[1:Time, 1:dof+1]
    @polyvar y[1:Time, 1:dof+1]
    @polyvar z[1:Time, 1:dof+1]

    all_vars = [vec(R_basic); vec(p_basic); vec(R); vec(c); vec(s); vec(x); vec(y); vec(z)]

    eq, ineq, obj_terms = Vector{Any}(), Vector{Any}(), Vector{Any}()

    # --- 3. 权重配置 (Weights) ---
    # 策略：强平滑，弱追踪，强边界惩罚(代替硬约束)
    w = (
        track_pos   = 10.0,   # 降低追踪权重，允许 SOS 优化出更滑的线
        track_rot   = 5.0,
        track_jnt   = 2.0,
        
        smooth_pos  = 50.0,   # 提高平滑权重
        smooth_rot  = 10.0,
        acc_pos     = 5.0,    # 二阶平滑(加速度)
        
        boundary    = 5000.0  # 边界条件的强惩罚
    )

    # --- 4. 构建约束与目标函数 ---
    
    # 辅助: 边界惩罚函数
    function add_boundary_penalty(t_idx, p_tgt, R_tgt, q_tgt)
        # Position
        d2_p = sum((p_basic[t_idx,:] - p_tgt).^2)
        push!(obj_terms, w.boundary * d2_p)
        # Rotation
        d2_R = sum((R_basic[t_idx,:,:] - R_tgt).^2)
        push!(obj_terms, w.boundary * d2_R)
        # Joints
        for k=1:dof
            d2_q = (c[t_idx,k]-cos(q_tgt[k]))^2 + (s[t_idx,k]-sin(q_tgt[k]))^2
            push!(obj_terms, w.boundary * d2_q)
        end
    end

    # 添加 起点 & 终点 的软约束
    add_boundary_penalty(1, start_pos, start_rot, start_q)
    add_boundary_penalty(Time, target_pos, target_rot, target_q)

    # 步长限制 (辅助不等式)
    max_step_sq = 0.8 * S^2
    world_bound = (5.0 * S)^2

    println("2. Building Model constraints...")
    
    for M = 1:Time
        # 世界边界
        push!(ineq, world_bound - p_basic[M,1]^2)
        push!(ineq, world_bound - p_basic[M,2]^2)
        push!(ineq, world_bound - p_basic[M,3]^2)

        # ---------------------------
        # A. 基座 (Floating Base)
        # ---------------------------
        # 运动学: Link 0 (Virtual Base) -> Joint 1 Frame
        X_base = make_SE3(R_basic[M,:,:], p_basic[M,1], p_basic[M,2], p_basic[M,3])
        X_j1_frame = X_base * T_base_offset
        
        # 将 R[M,1] 绑定到基座转换后的 Frame
        for i=1:3, j=1:3; push!(eq, R[M,1,i,j] - X_j1_frame[i,j]); end
        push!(eq, x[M,1] - X_j1_frame[1,4])
        push!(eq, y[M,1] - X_j1_frame[2,4])
        push!(eq, z[M,1] - X_j1_frame[3,4])
        
        # SO(3) 约束
        add_SO3_cons!(eq, R_basic[M,:,:])

        # 追踪目标 (基座)
        ref_p = rrt_ref[M, 1:3] .* S
        push!(obj_terms, w.track_pos * sum((p_basic[M,:] - ref_p).^2))
        
        ref_R = rpy2rot(rrt_ref[M, 4:6]...)
        push!(obj_terms, w.track_rot * sum((R_basic[M,:,:] - ref_R).^2))

        # 平滑目标 (基座)
        if M > 1
            # Step Limit Inequality
            step_sq = sum((p_basic[M,:] - p_basic[M-1,:]).^2)
            push!(ineq, max_step_sq - step_sq)
            
            # Smoothness Cost (Velocity)
            push!(obj_terms, w.smooth_pos * step_sq)
            push!(obj_terms, w.smooth_rot * sum((R_basic[M,:,:] - R_basic[M-1,:,:]).^2))
        end
        if M > 2
            # Smoothness Cost (Acceleration)
            acc_sq = sum((p_basic[M,:] - 2*p_basic[M-1,:] + p_basic[M-2,:]).^2)
            push!(obj_terms, w.acc_pos * acc_sq)
        end

        # 基座避障
        p_b = [p_basic[M,1], p_basic[M,2], p_basic[M,3]]
        for obs in obstacles
            d2 = sum((p_b - obs.center).^2)
            min_d2 = (obs.radius + base_r)^2 * safe_margin
            push!(ineq, d2 - min_d2)
        end

        # ---------------------------
        # B. 机械臂 (Manipulator Chain)
        # ---------------------------
        for k = 1:dof
            # 关节几何约束
            push!(eq, c[M,k]^2 + s[M,k]^2 - 1.0)
            push!(ineq, 1.0 - c[M,k]^2) # Box check
            push!(ineq, 1.0 - s[M,k]^2)

            # 正运动学递推: T_{k+1} = T_k * Rot(q_k) * Link_k
            X_curr = make_SE3(R[M,k,:,:], x[M,k], y[M,k], z[M,k])
            X_next = make_SE3(R[M,k+1,:,:], x[M,k+1], y[M,k+1], z[M,k+1])
            
            Act = Joint2SE3(c[M,k], s[M,k], 0, 0, 0)
            RHS = X_curr * Act * T_links[k]
            
            add_SE3_tran_cons!(eq, X_next, RHS)
            add_SO3_cons!(eq, R[M,k+1,:,:])

            # 追踪目标 (关节)
            q_tgt = rrt_ref[M, 6+k]
            push!(obj_terms, w.track_jnt * ((c[M,k]-cos(q_tgt))^2 + (s[M,k]-sin(q_tgt))^2))
            
            # 平滑目标 (关节)
            if M > 1
                diff_j = (c[M,k]-c[M-1,k])^2 + (s[M,k]-s[M-1,k])^2
                push!(obj_terms, w.smooth_rot * diff_j)
            end

            # 连杆避障 (采样检测)
            p_curr = [x[M,k], y[M,k], z[M,k]]
            p_next = [x[M,k+1], y[M,k+1], z[M,k+1]]
            
            for pt_idx in 0:(num_chk-1)
                alpha = pt_idx / (num_chk - 1.0)
                chk = p_curr + alpha * (p_next - p_curr)
                for obs in obstacles
                    d2 = sum((chk - obs.center).^2)
                    min_d2 = (obs.radius * safe_margin)^2
                    push!(ineq, d2 - min_d2)
                end
            end
        end
    end

    # --- 5. 求解 ---
    println("3. Preparing TSSOS Solver...")
    
    obj_poly = sum(obj_terms)
    
    # 清理多项式
    obj_clean = clean_poly(obj_poly)
    eq_clean = [clean_poly(p) for p in eq if !(isa(clean_poly(p), Number) && abs(clean_poly(p)) < 1e-8)]
    ineq_clean = [clean_poly(p) for p in ineq if !(isa(clean_poly(p), Number) && clean_poly(p) > -1e-8)]

    println("   Constraints: Eq=$(length(eq_clean)), Ineq=$(length(ineq_clean))")
    
    # [关键] 显式类型转换，避免 InexactError
    # 我们构建一个 Any 数组，然后让 Julia 自动处理内部的多项式类型
    pop_any = Vector{Any}()
    push!(pop_any, obj_clean)
    append!(pop_any, ineq_clean)
    append!(pop_any, eq_clean)
    
    # 使用一个零多项式来统一类型
    zero_poly = 0.0 * all_vars[1]
    pop_solver = [p + zero_poly for p in pop_any]
    
    # Mosek 参数: 适当放宽容差以获得可行解
    settings = mosek_para(1.0e-5, 1.0e-5, 1.0e-6, -1, 0)
    solve_order = 2 
    
    println("4. Calling TSSOS (Order $solve_order)...")
    time_start = time()
    opt, sol, data = cs_tssos_first(pop_solver, all_vars, solve_order; 
                                    numeq=length(eq_clean), 
                                    mosek_setting=settings, 
                                    CS="NC", TS="MD", solution=true, QUIET=false)
    elapsed = time() - time_start
    
    # --- 6. 结果处理 ---
    is_success = (data.flag == 1) && (sol !== nothing)
    
    if is_success
        println("\nSUCCESS! Optimization finished in $(round(elapsed, digits=2))s.")
        
        # 提取数值解
        val_map = Dict(all_vars[i] => sol[i] for i in 1:length(all_vars))
        
        p_traj = zeros(Time, 3)
        q_traj = zeros(Time, dof)
        R_traj = zeros(Time, 3, 3)
        
        for t=1:Time
            # Base Position
            for i=1:3; p_traj[t,i] = val_map[p_basic[t,i]]; end
            # Joint Angles
            for k=1:dof; q_traj[t,k] = atan(val_map[s[t,k]], val_map[c[t,k]]); end
            # Base Rotation
            for i=1:3, j=1:3; R_traj[t,i,j] = val_map[R_basic[t,i,j]]; end
        end
        
        # 还原真实尺度 (Un-scale)
        p_real = p_traj ./ S
        
        # 验证误差
        err_pos = norm(p_real[end,:] - target_pos./S)
        @printf("   Start Pos Error: %.4f m\n", norm(p_real[1,:] - start_pos./S))
        @printf("   End   Pos Error: %.4f m\n", err_pos)
        
        # 保存结构化数据供 MATLAB 使用
        # 必须显式permute R_base 以匹配 MATLAB [3,3,Time] 或保持 [Time,3,3] 并让 MATLAB 处理
        # 这里我们保存为 [Time, 3, 3] (Row-major compatible)
        save_data = Dict(
            "p_base" => p_real,
            "q_joints" => q_traj,
            "R_base" => R_traj, # MATLAB script handles dimensions
            "success" => true,
            "S" => S,
            "dof" => dof
        )
        
        out_file = "log_optimized_result.mat"
        matwrite(out_file, save_data)
        println("   Data saved to: $out_file")
    else
        println("\nFAILED. Solver did not converge.")
        println("Status: $(data.flag)")
    end
end

# --- Run ---
solve_trajectory(15)