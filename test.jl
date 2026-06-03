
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
    ##settings = mosek_para(1.0e-6, 1.0e-6, 0.1, -1, 0)
    
    settings = nothing

    opt,sol,data = cs_tssos_first(pop, var, order,numeq=eq_len,mosek_setting=settings, CS="NC", TS=false, MomentOne=false, solution=true, QUIET=false,ftol=0.01);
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
# 计算各部分长度
len_R_basic = Time * 9          # R_basic: Time×3×3 → 展平为Time*9
len_p_basic = Time * 3          # p_basic: Time×3 → 展平为Time*3
len_R = Time * (dof + 1) * 9    # R: Time×(dof+1)×3×3 → 展平为Time*(dof+1)*9
len_c = Time * dof              # c: Time×dof → 展平为Time*dof
len_s = Time * dof              # s: Time×dof → 展平为Time*dof
len_x = Time * (dof + 1)        # x: Time×(dof+1) → 展平为Time*(dof+1)
len_y = Time * (dof + 1)        # y: Time×(dof+1) → 展平为Time*(dof+1)
len_z = Time * (dof + 1)        # z: Time×(dof+1) → 展平为Time*(dof+1)

# 恢复变量（维度与原始定义一致）
R_basic_all = reshape(sol_flat[1:len_R_basic], Time, 3, 3)       # Time×3×3
p_basic_all = reshape(sol_flat[len_R_basic+1:len_R_basic+len_p_basic], Time, 3)  # Time×3（修正！）
R_all = reshape(sol_flat[len_R_basic+len_p_basic+1:len_R_basic+len_p_basic+len_R], Time, dof+1, 3, 3)  # Time×(dof+1)×3×3
c_all = reshape(sol_flat[len_R_basic+len_p_basic+len_R+1:len_R_basic+len_p_basic+len_R+len_c], Time, dof)  # Time×dof
s_all = reshape(sol_flat[len_R_basic+len_p_basic+len_R+len_c+1:len_R_basic+len_p_basic+len_R+len_c+len_s], Time, dof)  # Time×dof
x_all = reshape(sol_flat[len_R_basic+len_p_basic+len_R+len_c+len_s+1:len_R_basic+len_p_basic+len_R+len_c+len_s+len_x], Time, dof+1)  # Time×(dof+1)
y_all = reshape(sol_flat[len_R_basic+len_p_basic+len_R+len_c+len_s+len_x+1:len_R_basic+len_p_basic+len_R+len_c+len_s+len_x+len_y], Time, dof+1)  # Time×(dof+1)
z_all = reshape(sol_flat[len_R_basic+len_p_basic+len_R+len_c+len_s+len_x+len_y+1:end], Time, dof+1)  # Time×(dof+1)














    ##########打印等式约束验证##############
    #= 
    println( R_basic_all[1, 1, 1] - X_base_0[1, 1])

    println( R_basic_all[1, 1, 2] - X_base_0[1, 2])
    println(  R_basic_all[1, 1, 3] - X_base_0[1, 3])
    println(  R_basic_all[1, 2, 1] - X_base_0[2, 1])

    println(  R_basic_all[1, 2, 2] - X_base_0[2, 2])

    
    println(R_basic_all[1, 2, 3] - X_base_0[2, 3])
    println(R_basic_all[1, 3, 1] - X_base_0[3, 1])
    println(R_basic_all[1, 3, 2] - X_base_0[3, 2])
    println(R_basic_all[1, 3, 3] - X_base_0[3, 3])

    println(p_basic_all[1] - X_base_0[1, 4])
    println(p_basic_all[2] - X_base_0[2, 4])

    for M= 1:Time
            X_basic = make_SE3(R_basic_all[M,1:3,1:3], p_basic_all[M,1], p_basic_all[M,2], p_basic_all[M,3]) 
            X_0 = X_basic*T_base


            
            # 初始关节位姿约束
            println(R_all[M, 1,1, 1] - X_0[1, 1])
            println(R_all[M,  1,1, 2] - X_0[1, 2])
            println( R_all[M,  1,1, 3] -  X_0[1, 3])
            println( R_all[M, 1, 2, 1] -  X_0[2, 1])
            println( R_all[M, 1, 2, 2] -  X_0[2, 2])
            println( R_all[M, 1, 2, 3] -  X_0[2, 3])
            println( R_all[M, 1, 3, 1] -  X_0[3, 1])
            println( R_all[M, 1, 3, 2] -  X_0[3, 2])
            println( R_all[M, 1, 3, 3] -  X_0[3, 3])

            println( x_all[M,1] - X_0[1, 4])
            println( y_all[M,1] - X_0[2, 4])
            println( z_all[M,1] - X_0[3, 4])


            for k = 1:dof

                println( c_all[M,k]^2 + s_all[M,k]^2 - 1) # joint SO2 constrains

                Xk = make_SE3(R_all[M,k,:,:], x_all[M,k], y_all[M,k], z_all[M,k])
                Xkp1 = make_SE3(R_all[M,k+1,:,:], x_all[M,k+1], y_all[M,k+1], z_all[M,k+1])
                Act = Joint2SE3(c_all[M,k], s_all[M,k], 0, 0, 0)

                # eq = add_SE3_tran_cons(SE3_inverse(Tk) * Tkp1, T_list[k, :, :] * Act, eq)

               # eq = add_SO3_cons(R[M,k+1,:,:], eq) # SO3 constraints

                T = Xkp1 -Xk * Act * T_list[k, :, :]
                
                 println( T[1, 1])
                 println( T[1, 2])
                 println( T[1, 3])
                
                
                 println( T[2, 1])
                 println( T[2, 2])
                println( T[2, 3])
                
                
                 println( T[3, 1])
                 println( T[3, 2])
                 println( T[3, 3])
                
                 println( T[1, 4])
                 println( T[2, 4])
                 println( T[3, 4])    

            end
            
    end

    
    ## 末端目标位姿约束
    for i = 1:3
        for j = 1:3
             println( X_end_target[i,j] - R_all[end,end, i, j] )
        end
    end

     println( x_all[end,end] - X_end_target[1, 4])
     println( y_all[end,end] - X_end_target[2, 4] )
     println( z_all[end,end] - X_end_target[3, 4] )
    =#





    X_base_target_ture = make_SE3(R_basic_all[Time,1:3,1:3], p_basic_all[Time,1], p_basic_all[Time,2], p_basic_all[Time,3]) 
    X_0_target_ture  = X_base_target_ture * T_base




    X_end_target_ture = X_0_target_ture
    for k = 1:dof
        Act = Joint2SE3(c_all[Time,k], s_all[Time,k], 0, 0, 0)
        X_end_target_ture = X_end_target_ture * Act * T_list[k, :, :]
    end

    println("\n目标位姿:")
    println(round.(X_end_target; digits=6))

    println("\n真实位姿:")
    println(round.(X_end_target_ture; digits=6))



















        # ========== 保存日志 ==========
        moment = [convert(Matrix{Float64}, m) for m in data.moment]
        
        log = Dict{String,Any}(
            "sol" => sol,
            "dof" => dof,
            "Time" => Time,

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
        log = batch_test(dof,3)
        file_name = "log_" * string(dof) * "_" * string(id) * ".mat"
        matwrite(file_name, log)
    end
end