using DynamicPolynomials
using TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP
using Statistics

# ==========================================
# 读取RRT路径将末端和基座位置作为代价约束输入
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

function dhTransform(a, alpha, d, theta)
    ct, st = cos(theta), sin(theta)
    ca, sa = cos(alpha), sin(alpha)
    return [ct    -st*ca   st*sa   a*ct;
            st     ct*ca  -ct*sa   a*st;
            0.0    sa      ca      d;
            0.0    0.0     0.0     1.0]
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

function eul2rotm_num(r, p, y)
    cx, sx = cos(r), sin(r)
    cy, sy = cos(p), sin(p)
    cz, sz = cos(y), sin(y)
    
    Rx = [1 0 0; 0 cx -sx; 0 sx cx]
    Ry = [cy 0 sy; 0 1 0; -sin(p) 0 cy]
    Rz = [cz -sz 0; sz cz 0; 0 0 1]
    
    return Rz * Ry * Rx
end

# ==========================================
# 2. 数据处理函数
# ==========================================

function interpolate_rrt_path(rrt_path_raw, target_steps, S_scale)
    N = size(rrt_path_raw, 1)
    cols = size(rrt_path_raw, 2)
    path_interp = zeros(target_steps, cols)
    
    t_raw = range(0, 1, length=N)
    t_new = range(0, 1, length=target_steps)
    
    for c in 1:cols
        for i in 1:target_steps
            t = t_new[i]
            idx = findlast(t_raw .<= t + 1e-9)
            if idx === nothing; idx = 1; end
            if idx >= N; idx = N-1; end
            
            t1, t2 = t_raw[idx], t_raw[idx+1]
            val1, val2 = rrt_path_raw[idx, c], rrt_path_raw[idx+1, c]
            
            alpha = (t - t1) / (t2 - t1 + 1e-12)
            path_interp[i, c] = val1 + alpha * (val2 - val1)
        end
    end
    
    path_interp[:, 1:3] .*= S_scale
    return path_interp
end

# ==========================================
# 3. 核心规划逻辑
# ==========================================

function solve_smooth_planning(dof=3, Time=20)
    println("="^60)
    println("Step 1: Loading & Processing RRT Data...")
    
    file_name = "rrt_result.mat"
    if !isfile(file_name)
        println("Error: 'rrt_result.mat' not found.")
        return
    end
    
    mat_data = matread(file_name)
    rrt_raw = mat_data["rrt_path"]
    obs_info_raw = vec(mat_data["obs_info"])
    
    S = 0.1 
    path_ref = interpolate_rrt_path(rrt_raw, Time, S)
    println("RRT Path loaded. Original steps: $(size(rrt_raw,1)), Resampled: $Time")
    
# [关键修改] 自动检测障碍物类型 (球体 vs 盒子)
    obs_center = [0.0, 0.0, 0.0]
    obs_radius = 0.0
    
    if length(obs_info_raw) == 4
        # Case A: 新版 MATLAB 代码 (Sphere: [x, y, z, r])
        println("Detected Obstacle Type: SPHERE (from new MATLAB code)")
        
        # 直接读取中心和半径
        raw_center = obs_info_raw[1:3]
        raw_radius = obs_info_raw[4]
        
        # 缩放
        obs_center = raw_center .* S
        # 稍微缩小一点点 (0.95) 避免数值接触
        obs_radius = raw_radius * S * 0.95
        
    elseif length(obs_info_raw) == 6
        # Case B: 旧版 MATLAB 代码 (Box: [x, y, z, w, h, d])
        println("Detected Obstacle Type: BOX (fallback logic)")
        
        # 旧逻辑：计算中心和对角线
        center_offset = [obs_info_raw[4], obs_info_raw[5], obs_info_raw[6]] ./ 2.0
        raw_center = obs_info_raw[1:3] + center_offset
        
        obs_center = raw_center .* S
        half_diag = sqrt(sum(obs_info_raw[4:6].^2)) / 2.0
        obs_radius = (half_diag * S) * 0.93
    else
        println("Error: Unknown obstacle format length $(length(obs_info_raw))")
        return
    end
    
    obstacles = [(center=obs_center, radius=obs_radius)]

    println("Obstacle configured: Center=$(round.(obs_center, digits=3)), Radius=$(round(obs_radius, digits=3))")

    println("Step 2: Constructing SOS Model with Tracking Cost...")
    
    max_step_pos_sq = 0.2 * S^2
    max_step_rot_sq = 0.3^2
    
    D_H_A_list     = [0.6, 0.6, 0.5] .* S
    D_H_Alpha_list = fill(0.0, dof)
    D_H_D_list     = fill(0.0, dof)
    D_H_theta_list = fill(0.0, dof)
    
    T_list_num = [dhTransform(D_H_A_list[k], D_H_Alpha_list[k], D_H_D_list[k], D_H_theta_list[k]) for k in 1:dof]
    T_base_offset = [Matrix(1.0I, 3, 3) ([0.0; 0.0; 0.0]); 0 0 0 1]

    @polyvar R_basic[1:Time, 1:3, 1:3]
    @polyvar p_basic[1:Time, 1:3]
    @polyvar R[1:Time, 1:dof+1, 1:3, 1:3]
    @polyvar c[1:Time, 1:dof]
    @polyvar s[1:Time, 1:dof]
    @polyvar x[1:Time, 1:dof+1]
    @polyvar y[1:Time, 1:dof+1]
    @polyvar z[1:Time, 1:dof+1]

    all_vars = [vec(R_basic); vec(p_basic); vec(R); vec(c); vec(s); vec(x); vec(y); vec(z)]

    eq = Vector{Any}()   
    ineq = Vector{Any}()
    obj_terms = Vector{Any}() 
    
    # [FIXED] 重新平衡权重
    # RRT路径是折线，SOS是光滑曲线，不能强求贴合(Overfit)
    # 降低追踪权重，大幅增加平滑权重，让数学求解更容易收敛
    w_track_pos = 10.0   # 原 100.0
    w_track_rot = 5.0    # 原 50.0
    w_track_jnt = 2.0    # 原 20.0
    w_smooth    = 20.0   # 原 1.0 (增加平滑力度)

    start_ref = path_ref[1, :]
    end_ref   = path_ref[end, :]
    
    R_start_mat = eul2rotm_num(start_ref[4], start_ref[5], start_ref[6])
    for i=1:3, j=1:3; push!(eq, R_basic[1,i,j] - R_start_mat[i,j]); end
    for i=1:3; push!(eq, p_basic[1,i] - start_ref[i]); end
    for k=1:dof
        q_val = start_ref[6+k]
        push!(eq, c[1,k] - cos(q_val))
        push!(eq, s[1,k] - sin(q_val))
    end
    
    R_end_mat = eul2rotm_num(end_ref[4], end_ref[5], end_ref[6])
    for i=1:3, j=1:3; push!(eq, R_basic[Time,i,j] - R_end_mat[i,j]); end
    for i=1:3; push!(eq, p_basic[Time,i] - end_ref[i]); end
    for k=1:dof
        q_val = end_ref[6+k]
        push!(eq, c[Time,k] - cos(q_val))
        push!(eq, s[Time,k] - sin(q_val))
    end

    # ============================
    # 修复Scope问题：提前定义参数
    # ============================
    safe_margin = 0.98
    num_chk = 3

    for M = 1:Time
        X_basic = make_SE3(R_basic[M,:,:], p_basic[M,1], p_basic[M,2], p_basic[M,3])
        X_0 = X_basic * T_base_offset
        
        for i=1:3, j=1:3; push!(eq, R[M,1,i,j] - X_0[i,j]); end
        push!(eq, x[M,1] - X_0[1,4])
        push!(eq, y[M,1] - X_0[2,4])
        push!(eq, z[M,1] - X_0[3,4])
        
        add_SO3_cons!(eq, R_basic[M,:,:])
        for r_i in 1:3, r_j in 1:3
            push!(ineq, 1.0 - R_basic[M,r_i,r_j]^2)
        end
        
        if M > 1
            dist_sq_pos = sum((p_basic[M,:] - p_basic[M-1,:]).^2)
            push!(ineq, max_step_pos_sq - dist_sq_pos)
            push!(obj_terms, w_smooth * dist_sq_pos)
            
            rot_diff_sq = sum((R_basic[M,:,:] - R_basic[M-1,:,:]).^2)
            push!(ineq, max_step_rot_sq - rot_diff_sq)
            push!(obj_terms, w_smooth * rot_diff_sq)
            
            for k=1:dof
                jnt_diff = (c[M,k]-c[M-1,k])^2 + (s[M,k]-s[M-1,k])^2
                push!(obj_terms, w_smooth * jnt_diff)
            end
        end
        
        ref_curr = path_ref[M, :]
        
        err_pos = (p_basic[M,1]-ref_curr[1])^2 + (p_basic[M,2]-ref_curr[2])^2 + (p_basic[M,3]-ref_curr[3])^2
        push!(obj_terms, w_track_pos * err_pos)
        
        R_ref_curr = eul2rotm_num(ref_curr[4], ref_curr[5], ref_curr[6])
        err_rot = sum((R_basic[M,:,:] - R_ref_curr).^2)
        push!(obj_terms, w_track_rot * err_rot)
        
        for k = 1:dof
            push!(eq, c[M,k]^2 + s[M,k]^2 - 1.0)
            push!(ineq, 1.0 - c[M,k]^2)
            
            q_target = ref_curr[6+k]
            err_jnt = (c[M,k] - cos(q_target))^2 + (s[M,k] - sin(q_target))^2
            push!(obj_terms, w_track_jnt * err_jnt)
            
            X_k   = make_SE3(R[M,k,:,:], x[M,k], y[M,k], z[M,k])
            X_kp1 = make_SE3(R[M,k+1,:,:], x[M,k+1], y[M,k+1], z[M,k+1])
            Act   = Joint2SE3(c[M,k], s[M,k], 0, 0, 0)
            RHS   = X_k * Act * T_list_num[k]
            
            add_SE3_tran_cons!(eq, X_kp1, RHS)
            add_SO3_cons!(eq, R[M,k+1,:,:])
            
            p_curr = [x[M,k], y[M,k], z[M,k]]
            p_next = [x[M,k+1], y[M,k+1], z[M,k+1]]
            
            for pt_idx in 0:(num_chk-1)
                alpha = pt_idx / (num_chk - 1)
                chk_pt = p_curr + alpha * (p_next - p_curr)
                
                for obs in obstacles
                    dist_sq = sum((chk_pt - obs.center).^2)
                    min_dist_sq = (obs.radius * safe_margin)^2
                    push!(ineq, dist_sq - min_dist_sq)
                end
            end
        end

        p_base_center = [p_basic[M,1], p_basic[M,2], p_basic[M,3]]
        p_joint1      = [x[M,1], y[M,1], z[M,1]]
        for pt_idx in 0:(num_chk-1)
            alpha = pt_idx / (num_chk - 1)
            chk_pt = p_base_center + alpha * (p_joint1 - p_base_center)
            for obs in obstacles
                dist_sq = sum((chk_pt - obs.center).^2)
                min_dist_sq = (obs.radius * safe_margin)^2
                push!(ineq, dist_sq - min_dist_sq)
            end
        end
    end

    println("Step 3: Solving SOS Problem (Order 2)...")
    
    # 1. 清洗目标函数
    obj_poly = clean_poly(sum(obj_terms))
    
    # 2. 清洗等式约束
    eq_clean = Vector{Any}()
    for p in eq
        cp = clean_poly(p)
        if isa(cp, Number)
            if abs(cp) > 1e-8
                push!(eq_clean, cp)
            end
        else
            push!(eq_clean, cp)
        end
    end

    # 3. 清洗不等式约束
    ineq_clean = Vector{Any}()
    for p in ineq
        cp = clean_poly(p)
        if isa(cp, Number)
            if cp < -1e-8
                push!(ineq_clean, cp)
            end
        else
            push!(ineq_clean, cp)
        end
    end
    
    println("Original Eq count: $(length(eq)) -> Cleaned: $(length(eq_clean))")
    println("Original Ineq count: $(length(ineq)) -> Cleaned: $(length(ineq_clean))")
    
    pop_any = Vector{Any}()
    push!(pop_any, obj_poly)
    append!(pop_any, ineq_clean)
    append!(pop_any, eq_clean)
    
    zero_poly = 0.0 * all_vars[1]
    pop_solver = [p + zero_poly for p in pop_any]

    # ========================================================
    
    solve_order = 2 
    # [FIXED] 降低 Mosek 精度要求到 1e-4，防止 SLOW_PROGRESS 报错
    settings = mosek_para(1.0e-4, 1.0e-4, 1.0e-5, -1, 0)
    
    time_start = time()
    opt, sol, data = cs_tssos_first(pop_solver, all_vars, solve_order; 
                                    numeq=length(eq_clean), 
                                    mosek_setting=settings, 
                                    CS="NC", TS="MD", solution=true, QUIET=false)
    elapsed = time() - time_start

    if  (sol !== nothing)
        println("SUCCESS! Optimization solved in $(round(elapsed, digits=2))s.")
        
        val_map = Dict(all_vars[i] => sol[i] for i in 1:length(all_vars))
        
        p_basic_out = zeros(Time, 3)
        for t in 1:Time, i in 1:3
            p_basic_out[t, i] = val_map[p_basic[t, i]]
        end
        
        R_basic_out = zeros(Time, 3, 3)
        for t in 1:Time, i in 1:3, j in 1:3
            R_basic_out[t, i, j] = val_map[R_basic[t, i, j]]
        end
        
        c_out = zeros(Time, dof)
        s_out = zeros(Time, dof)
        for t in 1:Time, k in 1:dof
            c_out[t, k] = val_map[c[t, k]]
            s_out[t, k] = val_map[s[t, k]]
        end
        
        log_data = Dict(
            "dof" => dof,
            "Time" => Time,
            "S" => S,
            "obstacles" => obstacles,
            "rrt_ref" => path_ref,
            "p_basic" => p_basic_out,
            "R_basic" => R_basic_out,
            "c" => c_out,
            "s" => s_out
        )
        
        matwrite("log_smooth_result.mat", log_data)
        println("Result saved to 'log_smooth_result.mat' (Structured Format).")
    else
        println("FAILED. Solver flag: $(data.flag)")
    end
end

solve_smooth_planning(3, 20)