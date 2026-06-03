using DynamicPolynomials
using TSSOS ## TODO: use the official TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP

function solve_ik_trajectory(
    X_initial::Matrix{Float64},      # 初始末端位姿 (4×4 SE3矩阵)
    X_target::Matrix{Float64},       # 目标末端位姿 (4×4 SE3矩阵)
    dof::Int;                        # 自由度
    dh_params::Tuple{Vector,Vector,Vector,Vector}=nothing,  # DH参数 (a,alpha,d,theta)
    joint_limits::Tuple{Vector{Float64},Vector{Float64}}=nothing,  # (upper, lower) bounds in degrees
    T_base::Matrix{Float64}=Matrix{Float64}(I,4,4),  # 基座到关节0的变换
    obstacles::Vector=NamedTuple[],  # ✅ 修正：使用 NamedTuple 而不是 Obstacle
    safe_margin::Float64=1.2,        # 安全裕度系数
    num_check_points::Int=3,         # 每连杆检查点数
    num_waypoints::Int=1,            # 轨迹插值点数
    order::Int=2,                    # TSSOS多项式阶数
    QUIET::Bool=false                # TSSOS求解器静默模式
)
    # ========== 参数预处理 ==========
    # DH参数默认值
    if dh_params === nothing
        D_H_A_list = fill(0.5, dof)
        D_H_Alpha_list = fill(0.0, dof)
        D_H_D_list = fill(0.0, dof)
        D_H_theta_list = fill(0.0, dof)
    else
        D_H_A_list, D_H_Alpha_list, D_H_D_list, D_H_theta_list = dh_params
    end
    
    # 关节限位默认值
    if joint_limits === nothing
        ub_deg = [170.0, 45.0, 75.0, 135.0, 100.0, 180.0]
        lb_deg = [-170.0, -225.0, -250.0, -135.0, -100.0, -180.0]
    else
        ub_deg, lb_deg = joint_limits
    end
    ub = ub_deg * pi / 180.0
    lb = lb_deg * pi / 180.0
    
    # 生成关节变换矩阵列表
    T_list = zeros(dof, 4, 4)
    for k in 1:dof
        T_list[k, 1:4, 1:4] = dhTransform(D_H_A_list[k], D_H_Alpha_list[k],
                                          D_H_D_list[k], D_H_theta_list[k])
    end
    
    # ========== 轨迹插值 ==========
    X_waypoints = interpolate_SE3_trajectory(X_initial, X_target, num_waypoints)
    
    # ========== 为每个路径点求解IK ==========
    trajectory = Vector{Dict{String,Any}}()
    all_solutions = Matrix{Float64}(undef, dof, num_waypoints)
    
    for wp_idx in 1:num_waypoints
        X_goal = X_waypoints[wp_idx]
        
        # 构建多项式优化问题
        pop, var, eq_len = build_ik_polynomials(
            X_goal, dof, T_list, T_base, ub, lb, obstacles, safe_margin, num_check_points
        )
        
        # 求解
        time_start = time()
        opt, sol, data = cs_tssos_first(pop, var, order, numeq=eq_len, CS="NC", 
                                       TS=false, MomentOne=false, solution=true, QUIET=QUIET)
        elapsed = time() - time_start
        
        # 提取解
        if sol !== nothing && length(sol) > 0
            sol_flat = isa(sol, Vector{Vector{Float64}}) ? reduce(vcat, sol) : sol
            θ_sol = extract_joint_angles(sol_flat, dof)
            all_solutions[:, wp_idx] = θ_sol
            
            pos_err, rot_err = calculate_pose_error(X_goal, θ_sol, T_list, T_base)
            
            push!(trajectory, Dict(
                "waypoint_idx" => wp_idx,
                "target_pose" => X_goal,
                "joint_angles" => θ_sol,
                "success" => data.flag == 1,
                "elapsed" => elapsed,
                "pos_error" => pos_err,
                "rot_error" => rot_err
            ))
        else
            push!(trajectory, Dict(
                "waypoint_idx" => wp_idx,
                "target_pose" => X_goal,
                "joint_angles" => NaN * ones(dof),
                "success" => false,
                "elapsed" => elapsed,
                "error" => "No solution"
            ))
        end
    end
    
    # ========== 返回完整轨迹数据 ==========
    return Dict{String,Any}(
        "dof" => dof,
        "num_waypoints" => num_waypoints,
        "trajectory" => trajectory,
        "joint_angle_trajectory" => all_solutions,  # dof × num_waypoints 矩阵
        "joint_limits_deg" => (ub_deg, lb_deg),
        "dh_params" => (D_H_A_list, D_H_Alpha_list, D_H_D_list, D_H_theta_list),
        "overall_success" => all(t["success"] for t in trajectory)
    )
end

# ========== 辅助函数 ==========

# SE(3)螺旋插值
function interpolate_SE3_trajectory(T_start::Matrix{Float64}, T_end::Matrix{Float64}, n::Int)
    if n == 1
        return [T_end]
    end
    
    waypoints = Vector{Matrix{Float64}}(undef, n)
    R_start, p_start = T_start[1:3,1:3], T_start[1:3,4]
    R_end, p_end = T_end[1:3,1:3], T_end[1:3,4]
    
    # 使用Logarithmic map进行螺旋插值
    # 简化版本：线性插值位置和球面线性插值旋转
    for i = 1:n
        t = (i-1)/(n-1)
        
        # 位置线性插值
        p_interp = p_start + t * (p_end - p_start)
        
        # 旋转矩阵插值（简化版，实际应使用指数映射）
        # 这里使用球面线性插值的近似
        R_rel = R_start' * R_end
        # 转换为轴角表示
        angle = acos(clamp((tr(R_rel) - 1)/2, -1.0, 1.0))
        if abs(angle) < 1e-6
            R_interp = R_start
        else
            # 简单线性插值（非最优但可行）
            R_interp = R_start * exp(t * log(R_rel))
        end
        
        T_interp = [R_interp p_interp; 0 0 0 1]
        waypoints[i] = T_interp
    end
    
    return waypoints
end

# 构建IK多项式约束
function build_ik_polynomials(X_goal, dof, T_list, T_base, ub, lb, obstacles, safe_margin, num_check_points)
    @polyvar R_basic[1:3, 1:3] 
    @polyvar p_basic[1:3]
    @polyvar R[1:dof+1, 1:3, 1:3] 
    @polyvar c[1:dof]
    @polyvar s[1:dof]
    @polyvar x[1:dof+1]
    @polyvar y[1:dof+1]
    @polyvar z[1:dof+1]
    
    var = vcat(reshape(R_basic, 9), p_basic, reshape(R, (dof+1)*9), c, s, x, y, z)
    
    X_basic = make_SE3(R_basic, p_basic[1], p_basic[2], p_basic[3]) 
    X_0 = X_basic * T_base
    
    # 构建约束...
    eq = Polynomial[]
    ineq = Polynomial[]
    f_act = 0
    
    # 基座约束
    append!(eq, vec(R[1,:,:] - X_0[1:3,1:3]))
    append!(eq, [x[1] - X_0[1,4], y[1] - X_0[2,4], z[1] - X_0[3,4]])
    
    # 代价函数
    f_act += sum((R_basic - I).^2) + sum(p_basic.^2)
    
    # 关节约束...
    for k = 1:dof
        append!(eq, [c[k]^2 + s[k]^2 - 1])
        
        Xk = make_SE3(R[k,:,:], x[k], y[k], z[k])
        Xkp1 = make_SE3(R[k+1,:,:], x[k+1], y[k+1], z[k+1])
        Act = Joint2SE3(c[k], s[k], 0, 0, 0)
        
        append!(eq, add_SE3_tran_cons(Xkp1, Xk * Act * T_list[k,:,:], []))
        append!(eq, add_SO3_cons(R[k+1,:,:], []))
        
        mid = (ub[k] + lb[k]) / 2
        r = (ub[k] - lb[k]) / 2
        append!(ineq, [c[k] * cos(mid) + s[k] * sin(mid) - cos(r)])
        
        f_act += (1 - c[k])^2 + s[k]^2
    end
    
    # 末端约束
    append!(eq, vec(X_goal[1:3,1:3] - R[end,:,:]))
    append!(eq, [X_goal[1,4] - x[end], X_goal[2,4] - y[end], X_goal[3,4] - z[end]])
    
    f = 1.0 * f_act
    pop = vcat([f], ineq, eq)
    
    return pop, var, length(eq)
end

# 提取关节角度
function extract_joint_angles(sol_flat::Vector{Float64}, dof::Int)
    # 计算c和s的索引位置（根据变量定义顺序）
    # R_basic:9, p_basic:3, R:(dof+1)*9, c:dof, s:dof, x,y,z...
    r_size = (dof + 1) * 9
    c_start = 9 + 3 + 1
    s_start = c_start + dof
    
    c_sol = sol_flat[c_start:c_start+dof-1]
    s_sol = sol_flat[s_start:s_start+dof-1]
    
    return atan.(s_sol, c_sol)
end

# 计算位姿误差（修正索引警告）
function calculate_pose_error(X_target::Matrix{Float64}, θ_sol::Vector{Float64}, 
                              T_list::Array{Float64,3}, T_base::Matrix{Float64})
    X_current = T_base
    for k in eachindex(θ_sol)  # 使用eachindex替代1:length
        Act = JointSE3(cos(θ_sol[k]), sin(θ_sol[k]), 0, 0, 0)
        X_current = X_current * Act * T_list[k,:,:]
    end
    
    pos_err = norm(X_current[1:3,4] - X_target[1:3,4])
    R_err = X_current[1:3,1:3]' * X_target[1:3,1:3]
    angle_err = acos(clamp((tr(R_err) - 1) / 2, -1.0, 1.0))
    
    return pos_err, angle_err
end

# 定义6自由度机械臂
dof = 6

# DH参数 (a, alpha, d, theta)
dh_params = (
    [0.5, 0.5, 0.5, 0.5, 0.5, 0.5],  # a
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],  # alpha
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],  # d
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]   # theta
)

# 关节限位（度）
joint_limits = (
    [170.0, 45.0, 75.0, 135.0, 100.0, 180.0],  # 上限
    [-170.0, -225.0, -250.0, -135.0, -100.0, -180.0]  # 下限
)

# 定义初始和目标位姿
X_initial = Matrix{Float64}(I, 4, 4)  # 单位矩阵
X_target = [0.5 -1 0 2.0; 
            1 0.5 0 0.3; 
            0 0 1 0.5; 
            0 0 0 1]
obstacles = [
    (center=[0.5, 0.0, 0.5], radius=0.1),   # 障碍物1
    (center=[-0.2, 0.3, 0.3], radius=0.08), # 障碍物2
]
# 求解单点IK
result = solve_ik_trajectory(
    X_initial, X_target, 6,
    obstacles = obstacles,  # ✅ 正确传递
    safe_margin = 1.2
)


# 打印结果
if trajectory_result["overall_success"]
    angles = trajectory_result["joint_angle_trajectory"]  # 6×10矩阵
    println("关节轨迹（度）：")
    println(round.(rad2deg.(angles); digits=2))
end