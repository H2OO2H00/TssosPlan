using DynamicPolynomials
using TSSOS ## TODO: use the official TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP
using Statistics

@polyvar temp1[1:4, 1:4]
@polyvar temp2[1:4, 1:4]
temp_p = temp2 * 1.1 + temp1 * 1.1

function Joint2SE3(c, s, x, y, z)
    ## we always rotate about the z axis
    T = temp_p * 0
    T[1,1] = c
    T[2,2] = c
    T[1,2] = -s
    T[2,1] = s
    T[3,3] = 1
    
    T[1,4] = c * x - s * y
    T[2,4] = s * x + c * y
    T[3,4] = z
    T[4,4] = 1
    return T
end

function JointSE3(c, s, x, y, z)
    ## we always rotate about the z axis
    T = zeros(4,4)
    T[1,1] = c
    T[2,2] = c
    T[1,2] = -s
    T[2,1] = s
    T[3,3] = 1
    
    T[1,4] = c * x - s * y
    T[2,4] = s * x + c * y
    T[3,4] = z
    T[4,4] = 1
    return T
end


function SE3_Euler_num(y, p, r, lx, ly, lz)
    T = temp_p * 0
    T[1:3, 1:3] = rotz_num(y) * roty_num(p) * rotx_num(r)
    T[4,4] = 1.0
    T[1,4] = lx
    T[2,4] = ly
    T[3,4] = lz
    return T
end

function rotx_num(t)
    R = zeros(3,3)
    R[2,2] = cos(t)
    R[3,3] = cos(t)
    R[2,3] = -sin(t)
    R[3,2] = sin(t)
    R[1,1] = 1.0
    return R
end

function roty_num(t)
    R = zeros(3,3)
    R[1,1] = cos(t)
    R[3,3] = cos(t)
    R[1,3] = sin(t)
    R[3,1] = -sin(t)
    R[2,2] = 1.0
    return R
end

function rotz_num(t)
    R = zeros(3,3)
    R[1,1] = cos(t)
    R[2,2] = cos(t)
    R[1,2] = -sin(t)
    R[2,1] = sin(t)
    R[3,3] = 1.0
    return R
end

function quat2rot_num(w, x, y, z)
    R = zeros(3,3)
    nq = sqrt(w^2 + x^2 + y^2 + z^2)
    w = w / nq
    x = x / nq
    y = y / nq
    z = z / nq
    
    R[1,1] = 1 - 2 * (y^2 + z^2)
    R[2,2] = 1 - 2 * (x^2 + z^2)
    R[3,3] = 1 - 2 * (x^2 + y^2)
    
    R[1,2] = 2 * (x * y - w * z)
    R[1,3] = 2 * (w * y + x * z)
    R[2,3] = 2 * (y * z - w * x)
    
    R[2,1] = 2 * (x * y + w * z)
    R[3,1] = 2 * (- w * y + x * z)
    R[3,2] = 2 * (y * z + w * x)
    return R
end

function cross_(x, y) 
    z = temp_p[1:3, 1]
    z[1] = -x[3] * y[2] + x[2] * y[3]
    z[2] =  x[3] * y[1] - x[1] * y[3]
    z[3] = -x[2] * y[1] + x[1] * y[2]
    return z
end

function add_SO3_cons(R, eq)
    T = R' * R
#     print(T[1,1] - 1.0)
    append!(eq, [T[1,1] - 1.0])
    append!(eq, [T[2,2] - 1.0])
    append!(eq, [T[3,3] - 1.0])
    append!(eq, [T[1,2]])
    append!(eq, [T[1,3]])
    append!(eq, [T[2,3]])
    
    append!(eq, cross_(R[1,:], R[2, :]) - R[3,:])
    append!(eq, cross_(R[2,:], R[3, :]) - R[1,:])
    append!(eq, cross_(R[3,:], R[1, :]) - R[2,:])
    
    return eq
end

function add_SE3_tran_cons(T1, T2, eq)
    T = T1 - T2
    
    append!(eq, [T[1, 1]])
    append!(eq, [T[1, 2]])
    append!(eq, [T[1, 3]])
    
    
    append!(eq, [T[2, 1]])
    append!(eq, [T[2, 2]])
    append!(eq, [T[2, 3]])
    
    
    append!(eq, [T[3, 1]])
    append!(eq, [T[3, 2]])
    append!(eq, [T[3, 3]])
    
    append!(eq, [T[1, 4]])
    append!(eq, [T[2, 4]])
    append!(eq, [T[3, 4]])    
    return eq
end

function add_SO3_tran_cons(T1, T2, eq)
    T = T1 - T2
    
    append!(eq, [T[1, 1]])
    append!(eq, [T[1, 2]])
    append!(eq, [T[1, 3]])
    
    
    append!(eq, [T[2, 1]])
    append!(eq, [T[2, 2]])
    append!(eq, [T[2, 3]])
    
    
    append!(eq, [T[3, 1]])
    append!(eq, [T[3, 2]])
    append!(eq, [T[3, 3]])
    
    return eq
end


function make_SE3(R, x, y, z)
    T = temp_p * 0
    T[1:3, 1:3] = R
    T[1,4] = x
    T[2,4] = y
    T[3,4] = z
    T[4,4] = 1.0
    return T
end

function SE3_inverse(T)
    Tnew = T
    Tnew[1:3, 1:3] = T[1:3, 1:3]'
    Tnew[1:3, 4] = - T[1:3, 1:3]' * T[1:3, 4]
    return Tnew
end



function dhTransform(a, alpha, d, theta)
    # 计算DH参数对应的齐次变换矩阵
    T = [cos(theta)      -sin(theta)*cos(alpha)   sin(theta)*sin(alpha)   a*cos(theta);
         sin(theta)       cos(theta)*cos(alpha)  -cos(theta)*sin(alpha)   a*sin(theta);
         0.0              sin(alpha)             cos(alpha)              d;
         0.0              0.0                    0.0                     1.0]
    return T
end



function make_SE3_numeric(R::AbstractMatrix, x::Real, y::Real, z::Real)
    T = zeros(4,4)
    T[1:3, 1:3] = R
    T[1,4] = x
    T[2,4] = y
    T[3,4] = z
    T[4,4] = 1.0
    return T
end

function batch_test(dof,Time)


    # 定义障碍物：球体，提供多个障碍物支持
    obstacles = [
        (center=[0.5, 0.0, 0.5], radius=0.1),  # 障碍物1
        (center=[-0.2, 0.3, 0.3], radius=0.08), # 障碍物2
    ]
    safe_margin = 1.2  # 安全裕度系数（>1表示额外安全距离）
    
    # 检查点数量（每根连杆上均匀采样点数）
    num_check_points = 3  # 起点、中点、终点

    ub = [170, 45, 75, 135, 100, 180] * pi / 180
    lb = [-170, -225, -250, -135, -100, -180] * pi / 180
    d_theta_max= 60 * pi / 180  # 每个时间步长内关节角的最大变化量

    ## D_H parameters
    D_H_A_list = [0.5, 0.5, 0.5, 0.5, 0.5, 0.5]
    D_H_Alpha_list = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    D_H_D_list = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    D_H_theta_list = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]



    #基座初始位姿
    X_base_0 = [
        1.0 0.0 0.0 0.5
        0.0 1.0 0.0 0.3 
        0.0 0.0 1.0 5.0
        0.0 0.0 0.0 1.0
    ]
    #初始关节角
    theta_list_0 =  [0.0, 0.0, 0.0, 0.0, 0.0, 0.0] * pi / 180

    #基座目标位姿
    R_X_base = rotx_num(0.0)
    # 平移向量
    P_X_base = [0.5, 0.3, 5.0]
    # 基座真实变换矩阵(从世界坐标系到基座坐标系)
    X_base_target = [
        R_X_base[:,1]... P_X_base[1]
        R_X_base[:,2]... P_X_base[2]
        R_X_base[:,3]... P_X_base[3]
        0.0 0.0 0.0 1.0
    ]
    # 基座变换矩阵(从基座坐标系到第一个关节坐标系)
    P_T_base = [1.0, 0.0, 0.0]
    R_T_base = rotx_num(0.0)
    T_base = [
        R_T_base[:,1]... P_T_base[1]
        R_T_base[:,2]... P_T_base[2]
        R_T_base[:,3]... P_T_base[3]
        0.0 0.0 0.0 1.0
    ]
    X_0_target = X_base_target * T_base

    
    # 末端目标位姿
    T_list = zeros(dof, 4, 4)
    T_list[1, :, :] = Matrix(1.0I, 4, 4)
    T_list[:, 4, 4] .= 1.0

    for k = 1:dof
        T_list[k, 1:4, 1:4] = dhTransform(D_H_A_list[k], D_H_Alpha_list[k], D_H_D_list[k], D_H_theta_list[k])
    end



    theta_list =  [0.0, -90.0, 90.0, -120.0, -50.0, -10.0] * pi / 180
    X_end_target = X_0_target
    for k = 1:dof
        Act = JointSE3(cos(theta_list[k]), sin(theta_list[k]), 0, 0, 0)
        X_end_target = X_end_target * Act * T_list[k, :, :]
    end
    println("\n目标位姿:")
    println(round.(X_end_target; digits=6))
    # ========== 添加X_basic变换代价（加权时序惩罚） ==========
    # 权重系数（可根据需要调整为矩阵形式）
    weight_rot_base = 1.0    # 旋转基座权重
    weight_trans_base = 1.0  # 平移基座权重
    weight_rot_smooth = 0.5  # 旋转平滑权重（可小于基座权重）
    weight_trans_smooth = 0.5 # 平移平滑权重
    weight_rot_dof = 1.0     # 关节角权重








    @polyvar R_basic[1:Time,1:3, 1:3] 
    @polyvar p_basic[1:Time,1:3]
    @polyvar R[1:Time,1:dof+1, 1:3, 1:3] 
    @polyvar c[1:Time,1:dof]
    @polyvar s[1:Time,1:dof]
    @polyvar x[1:Time,1:dof+1]
    @polyvar y[1:Time,1:dof+1]
    @polyvar z[1:Time,1:dof+1]

    var = append!(
                    reshape(R_basic, Time*9),
                    reshape(p_basic, Time*3),
                    reshape(R, Time*(dof+1)*9),
                    reshape(c, Time*dof),
                    reshape(s, Time*dof),
                    reshape(x, Time*(dof+1)),  # ✅ 修正：dof+1
                    reshape(y, Time*(dof+1)),  # ✅ 修正：dof+1
                    reshape(z, Time*(dof+1))   # ✅ 修正：dof+1
                )
    # print(var)
    eq = [temp_p[1,1] * 0]
    #初始基座姿态约束
    eq[1] = R_basic[1, 1, 1] - X_base_0[1, 1]
    append!(eq, [R_basic[1, 1, 2] - X_base_0[1, 2]])
    append!(eq, [R_basic[1, 1, 3] - X_base_0[1, 3]])
    append!(eq, [R_basic[1, 2, 1] - X_base_0[2, 1]])
    append!(eq, [R_basic[1, 2, 2] - X_base_0[2, 2]])
    append!(eq, [R_basic[1, 2, 3] - X_base_0[2, 3]])
    append!(eq, [R_basic[1, 3, 1] - X_base_0[3, 1]])
    append!(eq, [R_basic[1, 3, 2] - X_base_0[3, 2]])
    append!(eq, [R_basic[1, 3, 3] - X_base_0[3, 3]])

    append!(eq, [p_basic[1] - X_base_0[1, 4]])
    append!(eq, [p_basic[2] - X_base_0[2, 4]])
    append!(eq, [p_basic[3] - X_base_0[3, 4]])
    ineq = []
    f_act = 0.0
    for M= 1:Time
            X_basic = make_SE3(R_basic[M,1:3,1:3], p_basic[M,1], p_basic[M,2], p_basic[M,3]) 
            X_0 = X_basic*T_base


            
            # 初始关节位姿约束
            append!(eq, [R[M, 1,1, 1] - X_0[1, 1]])
            append!(eq, [R[M,  1,1, 2] - X_0[1, 2]])
            append!(eq, [R[M,  1,1, 3] -  X_0[1, 3]])
            append!(eq, [R[M, 1, 2, 1] -  X_0[2, 1]])
            append!(eq, [R[M, 1, 2, 2] -  X_0[2, 2]])
            append!(eq, [R[M, 1, 2, 3] -  X_0[2, 3]])
            append!(eq, [R[M, 1, 3, 1] -  X_0[3, 1]])
            append!(eq, [R[M, 1, 3, 2] -  X_0[3, 2]])
            append!(eq, [R[M, 1, 3, 3] -  X_0[3, 3]])

            append!(eq, [x[M,1] - X_0[1, 4]])
            append!(eq, [y[M,1] - X_0[2, 4]])
            append!(eq, [z[M,1] - X_0[3, 4]])

            # ========== 添加基座变换代价（加权时序惩罚） ==========
            if M == 1
                # 第一时刻：惩罚与初始位姿X_base_0的偏差
                R0 = X_base_0[1:3, 1:3]  # 提取初始旋转矩阵
                p0 = X_base_0[1:3, 4]    # 提取初始平移向量
                
                # 旋转代价: weight_rot_base * ||R_basic[1] - R0||_F²
                for i in 1:3, j in 1:3
                    f_act += weight_rot_base * (R_basic[1, i, j] - R0[i, j])^2
                end
                
                # 平移代价: weight_trans_base * ||p_basic[1] - p0||²
                for i in 1:3
                    f_act += weight_trans_base * (p_basic[1, i] - p0[i])^2
                end
            else
                # 后续时刻：惩罚与前一时刻的偏差（轨迹平滑性代价）
                # 旋转代价: weight_rot_smooth * ||R_basic[M] - R_basic[M-1]||_F²
                for i in 1:3, j in 1:3
                    f_act += weight_rot_smooth * (R_basic[M, i, j] - R_basic[M-1, i, j])^2
                end
                
                # 平移代价: weight_trans_smooth * ||p_basic[M] - p_basic[M-1]||²
                for i in 1:3
                    f_act += weight_trans_smooth * (p_basic[M, i] - p_basic[M-1, i])^2
                end
            end



            for k = 1:dof

                append!(eq, [c[M,k]^2 + s[M,k]^2 - 1]) # joint SO2 constrains

                Xk = make_SE3(R[M,k,:,:], x[M,k], y[M,k], z[M,k])
                Xkp1 = make_SE3(R[M,k+1,:,:], x[M,k+1], y[M,k+1], z[M,k+1])
                Act = Joint2SE3(c[M,k], s[M,k], 0, 0, 0)

                # eq = add_SE3_tran_cons(SE3_inverse(Tk) * Tkp1, T_list[k, :, :] * Act, eq)
                eq = add_SE3_tran_cons(Xkp1, Xk * Act * T_list[k, :, :], eq)
                eq = add_SO3_cons(R[M,k+1,:,:], eq) # SO3 constraints
                mid = (ub[k] + lb[k]) / 2
                r = (ub[k] - lb[k]) / 2

                append!(ineq, [c[M,k] * cos(mid) + s[M,k] * sin(mid) - cos(r)])
                # ref angle: 0 for all links
                f_act = f_act + (1 - c[M,k])^2 + s[M,k]^2
                # ========== 关节角变换约束 ==========
                if M == 1

                    f_act += weight_rot_dof  * ((sin(theta_list_0[k]) -s[M,k])^2  + (cos(theta_list_0[k]) - c[M,k])^2 )

                else
                    f_act += weight_rot_dof  * ((s[M-1,k] -s[M,k])^2  + (c[M-1,k] - c[M,k])^2 )
                    append!(ineq, [c[M,k] * c[M-1,k] + s[M,k] * s[M-1,k] - cos(d_theta_max)])
                end


                # ========== 添加避障约束 ==========
                # 在连杆k上采样检查点（起点、中点、终点）
                for pt_idx in 0:(num_check_points-1)
                    alpha = pt_idx / (num_check_points - 1)  # 0到1的插值系数
                    if pt_idx == 0
                        check_point = Xk[1:3, 4]  # 起点
                    elseif pt_idx == num_check_points-1
                        check_point = Xkp1[1:3, 4]  # 终点
                    else
                        # 中点：线性插值
                        check_point = Xk[1:3, 4] + alpha * (Xkp1[1:3, 4] - Xk[1:3, 4])
                    end
                    
                    # 对每个障碍物添加距离约束
                    for (obs_idx, obs) in enumerate(obstacles)
                        # 距离平方约束：||check_point - obs_center||² >= (obs_radius * safe_margin)²
                        dist_sq = (check_point[1] - obs.center[1])^2 + 
                                (check_point[2] - obs.center[2])^2 + 
                                (check_point[3] - obs.center[3])^2
                        
                        min_dist_sq = (obs.radius * safe_margin)^2
                        #append!(ineq, [dist_sq - min_dist_sq])
                    end
                end

            end
            
    end

    
    ## 末端目标位姿约束
    for i = 1:3
        for j = 1:3
            append!(eq, [X_end_target[i,j] - R[end,end, i, j] ])
        end
    end

    append!(eq, [ x[end,end] - X_end_target[1, 4] ])
    append!(eq, [ y[end,end] - X_end_target[2, 4] ])
    append!(eq, [ z[end,end] - X_end_target[3, 4] ])


    f = 1.0 * f_act #  + f_R + f_p # * 1e-5 # 1e-3 * sum(var.^2)
    pop = append!([f], ineq, eq)


    eq_len = length(eq)
    order = 2
    
    time_start = time()
    opt,sol,data = cs_tssos_first(pop, var, order, numeq=eq_len, CS="NC", TS=false, MomentOne=false, solution=true, QUIET=false);
    time_end = time()
    println("求解完成")
    println(sol)
    ## the sparse moment matrix

    elapsed = time_end - time_start


    # 1. 解（sol）：展平嵌套向量
    if isa(sol, Vector{Vector{Float64}}) && !isempty(sol)
        sol_flat = reduce(vcat, sol)  # 将[[c1,s1],[c2,s2],...]展平为[c1,s1,c2,s2,...]
    else
        sol_flat = sol
    end

    println(sol_flat)
    vars_per_time = 9 + 3 + 9*(dof+1) + 2*dof + 3*(dof+1)  # R_basic + p_basic + R + c/s + x/y/z
    total_vars_expected = vars_per_time * Time

    # ---------------------- 提取并打印关节角度对比 ----------------------
    if sol_flat !== nothing && length(sol_flat) >= total_vars_expected
        println("="^60)
        println("PUMA机械臂 轨迹IK求解完成 (DOF=$dof, Time=$Time)")
        
    # ========== 动态计算各变量索引 ==========
    r_basic_start = 1; r_basic_len = 9 * Time
    p_basic_start = r_basic_start + r_basic_len; p_basic_len = 3 * Time
    R_start = p_basic_start + p_basic_len; R_len = 9 * Time * (dof + 1)  # 9=3×3
    c_start = R_start + R_len; c_len = dof * Time
    s_start = c_start + c_len; s_len = dof * Time
    x_start = s_start + s_len; x_len = (dof + 1) * Time
    y_start = x_start + x_len; y_len = (dof + 1) * Time
    z_start = y_start + y_len; z_len = (dof + 1) * Time
    
# 还原各变量（确保维度正确）
R_basic_all = reshape(sol_flat[r_basic_start:r_basic_start+r_basic_len-1], Time, 3, 3)  # Time×3×3
p_basic_all = reshape(sol_flat[p_basic_start:p_basic_start+p_basic_len-1], 3, Time)       # 3×Time（列优先还原）
R_all = reshape(sol_flat[R_start:R_start+R_len-1], Time, dof+1, 3, 3)                   # Time×(dof+1)×3×3
c_all = reshape(sol_flat[c_start:c_start+c_len-1], Time, dof)                           # Time×dof
s_all = reshape(sol_flat[s_start:s_start+s_len-1], Time, dof)                           # Time×dof
x_all = reshape(sol_flat[x_start:x_start+x_len-1], dof+1, Time)                         # (dof+1)×Time
y_all = reshape(sol_flat[y_start:y_start+y_len-1], dof+1, Time)                         # (dof+1)×Time
z_all = reshape(sol_flat[z_start:z_start+z_len-1], dof+1, Time)                         # (dof+1)×Time
        # 计算关节角度（弧度→度）
        θ_all_rad = atan.(s_all, c_all)  # dim: dof × Time
        θ_all_deg = rad2deg.(θ_all_rad)

        # ========== 打印关节角度对比 ==========
        println("\n--- 各时刻状态 ---")
        X_trajectory = Matrix{Float64}[]
        
        for t in 1:Time
            println("\n【时刻 $t】")
            
            # 1. 关节角度
            println("关节角度（度）: $(round.(θ_all_deg[t,:]; digits=2))")
            
            # 2. 基座变换
            R_basic_mat = R_basic_all[t, :, :] 
            p_basic_vec = p_basic_all[:, t]
            
            X_basic_sol = make_SE3_numeric(R_basic_mat, p_basic_vec...)
            X_0_sol = X_basic_sol * T_base
            
            println("基座位置: $(round.(X_basic_sol[1:3,4]; digits=4))")
            
            # 3. 末端位姿
            X_end_true = X_0_sol
            for k = 1:dof
                Act = JointSE3(cos(θ_all_rad[t,k]), sin(θ_all_rad[t,k]), 0, 0, 0)
                X_end_true = X_end_true * Act * T_list[k,:,:]
            end
            
            push!(X_trajectory, X_end_true)
            println("末端位置: $(round.(X_end_true[1:3,4]; digits=4)) m")
        end

        # ========== 仅最后时刻打印与目标差距 ==========
        if Time >= 1
            println("\n" * "="^60)
            println("--- 最终结果验证（仅最后时刻）---")
            
            t_last = Time
            X_end_last = X_trajectory[t_last]
            
            println("\n目标关节角（度）: $(round.(rad2deg.(theta_list); digits=2))")
            println("求解关节角（度）: $(round.(θ_all_deg[:, t_last]; digits=2))")
            
            println("\n目标位姿:")
            println(round.(X_end_target; digits=6))
            println("\n求解位姿:")
            println(round.(X_end_last; digits=6))
            
            # 计算误差
            pos_err = norm(X_end_last[1:3,4] - X_end_target[1:3,4])
            R_err = X_end_last[1:3,1:3]' * X_end_target[1:3,1:3]
            angle_err = acos(clamp((tr(R_err) - 1) / 2, -1.0, 1.0))
            
            println("\n位置误差: $(round(pos_err; digits=6)) m")
            println("旋转误差: $(round(angle_err; digits=6)) rad")
            
            # 判断求解质量
            if pos_err < 1e-3 && angle_err < 1e-2
                println("✅ 求解精度满足要求")
            else
                println("⚠️  求解精度不足，请检查约束或权重")
            end
        end
        # ========== 验证等式约束残差 ==========
println("
--- 验证等式约束残差 ---")

# 1. 初始基座姿态约束残差（旋转+平移）
# 初始基座旋转：R_basic[1] vs X_base_0[1:3,1:3]
R_basic_1 = R_basic_all[:,:,1]
X_base_0_rot = X_base_0[1:3,1:3]
res_eq_base_rot = vec(R_basic_1 - X_base_0_rot)
println("初始基座旋转约束残差范数: ", norm(res_eq_base_rot))

# 初始基座平移：p_basic[1] vs X_base_0[1:3,4]
res_eq_base_trans = p_basic_all[:,1] - X_base_0[1:3,4]
println("初始基座平移约束残差范数: ", norm(res_eq_base_trans))


# 2. 各时刻基座旋转约束残差（R[M,1] vs X_0[1:3,1:3]）
res_eq_base_rot_M = zeros(Time, 9)  # 存储每个时刻的残差（展平为9维）
for M in 1:Time
    # 计算当前时刻基座位姿X_0 = X_basic[M] * T_base
    R_basic_M = R_basic_all[:,:,M]
    p_basic_M = p_basic_all[:,M]
    X_basic_M = make_SE3_numeric(R_basic_M, p_basic_M...)
    X_0_M = X_basic_M * T_base
    X_0_M_rot = X_0_M[1:3,1:3]
    
    # R[M,1]是第M时刻第一个连杆的旋转矩阵（对应基座到第一个关节的变换）
    R_M1 = R_all[M,1,:,:]
    res_eq_base_rot_M[M,:] = vec(R_M1 - X_0_M_rot)
end
println("各时刻基座旋转约束残差最大值: ", maximum(norm.(eachrow(res_eq_base_rot_M))))
println("各时刻基座旋转约束残差平均值: ", mean(norm.(eachrow(res_eq_base_rot_M))))


# 3. 关节SO₂约束残差（c² + s² - 1）
res_eq_joint_so2 = zeros(dof, Time)
for M in 1:Time, k in 1:dof
    res_eq_joint_so2[k,M] = c_all[k,M]^2 + s_all[k,M]^2 - 1
end
println("关节SO₂约束残差最大值: ", maximum(abs.(res_eq_joint_so2)))
println("关节SO₂约束残差平均值: ", mean(abs.(res_eq_joint_so2)))


# 4. 连杆间变换约束残差（Xkp1 - Xk·Act·T_list[k]）
res_eq_se3_tran = zeros(dof, Time)
for M in 1:Time, k in 1:dof
    # 提取当前连杆k的位姿Xk
    R_Mk = R_all[M,k,:,:]
    x_Mk = x_all[k,M]
    y_Mk = y_all[k,M]
    z_Mk = z_all[k,M]
    Xk = make_SE3_numeric(R_Mk, x_Mk, y_Mk, z_Mk)
    
    # 提取下一连杆k+1的位姿Xkp1
    R_Mk1 = R_all[M,k+1,:,:]
    x_Mk1 = x_all[k+1,M]
    y_Mk1 = y_all[k+1,M]
    z_Mk1 = z_all[k+1,M]
    Xkp1 = make_SE3_numeric(R_Mk1, x_Mk1, y_Mk1, z_Mk1)
    
    # 计算理论位姿：Xk·Act·T_list[k]
    Act = Joint2SE3(c_all[k,M], s_all[k,M], 0, 0, 0)
    X_target = Xk * Act * T_list[k,:,:]
    
    # 残差：Xkp1 - X_target（展平计算范数）
    res_eq_se3_tran[k,M] = norm(vec(Xkp1 - X_target))
end
println("连杆间变换约束残差最大值: ", maximum(res_eq_se3_tran))
println("连杆间变换约束残差平均值: ", mean(res_eq_se3_tran))


# 5. SO₃约束残差（旋转矩阵的正交性与叉乘条件）
res_eq_so3 = zeros(Time, dof, 9)  # 存储每个约束的9个残差项
for M in 1:Time, k in 1:dof
    R_Mk1 = R_all[M,k+1,:,:]
    T = R_Mk1' * R_Mk1  # 正交性约束：T应为单位阵
    
    # 正交性残差：T[i,i]-1 和 T[i,j]（i≠j）
    res_so3_ortho = [T[1,1]-1, T[2,2]-1, T[3,3]-1, T[1,2], T[1,3], T[2,3]]
    
    # 叉乘约束残差：cross(R[1,:], R[2,:]) - R[3,:]
    cross_res = cross_(R_Mk1[1,:], R_Mk1[2,:]) - R_Mk1[3,:]
    
    # 合并残差
    res_eq_so3[M,k,:] = [res_so3_ortho; cross_res]
end
println("SO₃约束残差最大值: ", maximum(abs.(res_eq_so3)))
println("SO₃约束残差平均值: ", mean(abs.(res_eq_so3)))


# 6. 末端目标位姿约束残差（旋转+平移）
# 旋转残差：R[end,end] vs X_end_target[1:3,1:3]
R_end = R_all[end,end,:,:]
res_rot = vec(R_end - X_end_target[1:3,1:3])
# 平移残差：x/y/z[end] vs X_end_target[1:3,4]
res_trans = [x_all[dof,end] - X_end_target[1,4], 
             y_all[dof,end] - X_end_target[2,4], 
             z_all[dof,end] - X_end_target[3,4]]
# 合并残差
res_eq_end_pose = [res_rot; res_trans]
println("末端目标位姿约束残差范数: ", norm(res_eq_end_pose))
        # ========== 保存日志 ==========
        moment = [convert(Matrix{Float64}, m) for m in data.moment]
        
        log = Dict{String,Any}(
            "sol" => sol,
            "dof" => dof,
            "Time" => Time,
            "joint_angles_deg" => θ_all_deg,
            "trajectory" => X_trajectory,
            "final_pos_error" => Time >= 1 ? pos_err : NaN,
            "final_rot_error" => Time >= 1 ? angle_err : NaN,
            "elapsed" => elapsed,
            "flag" => data.flag,
            "success" => data.flag == 1 && Time >= 1 && pos_err < 1e-3
        )
    else
        println("求解失败：期望长度 $total_vars_expected, 实际 $(length(sol_flat))")
        log = Dict{String, Any}(
            "dof" => dof,
            "elapsed" => elapsed,
            "success" => false,
            "error" => "Invalid solution"
        )
    end
    
    
    
    return log
end


for dof = [6] # , 7, 10, 15, 20, 25, 30, 40]
    for id = 1:1 # 50
        log = batch_test(dof,2)
        file_name = "log_" * string(dof) * "_" * string(id) * ".mat"
        matwrite(file_name, log)
    end
end