using DynamicPolynomials
using TSSOS ## TODO: use the official TSSOS
using MAT
using LinearAlgebra
using Printf
using JuMP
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
function batch_test(dof)
    ## generate random arm 
    x_bar = rand(dof, 1) #* 0.5
    y_bar = rand(dof, 1) #* 0
    z_bar = rand(dof, 1) #* 0




    ub = [170, 45, 75, 135, 100, 180] * pi / 180
    lb = [-170, -225, -250, -135, -100, -180] * pi / 180













    
    ## generate random rotation offset
    T_list = zeros(dof, 4, 4)
    T_list[1, :, :] = Matrix(1.0I, 4, 4)
    T_list[:, 4, 4] .= 1.0

    for k = 1:dof
        T_list[k, 1:3, 1:3] = rotx_num(2 * rand(Float64) * pi) * roty_num(2 * rand(Float64) * pi) * rotz_num(2 * rand(Float64) * pi)
    end
    
    ## generate random feasible end pose by forward kinematics
    theta_list =  [0.0, -90.0, 90.0, -120.0, -50.0, -10.0] * pi / 180
    T_end = Matrix(1.0I, 4, 4)
    for k = 1:dof
        Act = JointSE3(cos(theta_list[k]), sin(theta_list[k]), x_bar[k], y_bar[k], z_bar[k])
        T_end = T_end * Act * T_list[k, :, :]
    end










    
    @polyvar R[1:dof+1, 1:3, 1:3] 
    @polyvar c[1:dof]
    @polyvar s[1:dof]
    @polyvar x[1:dof+1]
    @polyvar y[1:dof+1]
    @polyvar z[1:dof+1]
    var = append!(reshape(R, (1+dof) * 9), c, s, x, y, z)
    # print(var)
    
    ## base link
    eq = [temp_p[1,1] * 0]

    eq[1] = R[1, 1, 1] - 1.0
    append!(eq, [R[1, 1, 2] - 0.0])
    append!(eq, [R[1, 1, 3] - 0.0])
    append!(eq, [R[1, 2, 1] - 0.0])
    append!(eq, [R[1, 2, 2] - 1.0])
    append!(eq, [R[1, 2, 3] - 0.0])
    append!(eq, [R[1, 3, 1] - 0.0])
    append!(eq, [R[1, 3, 2] - 0.0])
    append!(eq, [R[1, 3, 3] - 1.0])

    append!(eq, [x[1] - 0.0])
    append!(eq, [y[1] - 0.0])
    append!(eq, [z[1] - 0.0])
    ineq = []
    f_act = 0

    for k = 1:dof

        append!(eq, [c[k]^2 + s[k]^2 - 1]) # joint SO2 constrains

        Tk = make_SE3(R[k,:,:], x[k], y[k], z[k])
        Tkp1 = make_SE3(R[k+1,:,:], x[k+1], y[k+1], z[k+1])
        Act = Joint2SE3(c[k], s[k], x_bar[k], y_bar[k], z_bar[k])

        # eq = add_SE3_tran_cons(SE3_inverse(Tk) * Tkp1, T_list[k, :, :] * Act, eq)
        eq = add_SE3_tran_cons(Tkp1, Tk * Act * T_list[k, :, :], eq)
        eq = add_SO3_cons(R[k+1,:,:], eq) # SO3 constraints
        mid = (ub[k] + lb[k]) / 2
        r = (ub[k] - lb[k]) / 2
        
        append!(ineq, [c[k] * cos(mid) + s[k] * sin(mid) - cos(r)])  
        # ref angle: 0 for all links
        f_act = f_act + (1 - c[k])^2 + s[k]^2
    end
    
    ## end constraints 
    for i = 1:3
        for j = 1:3
            append!(eq, [ T_end[i,j] - R[end, i, j] ])
        end
    end

    append!(eq, [ x[end] - T_end[1, 4] ])
    append!(eq, [ y[end] - T_end[2, 4] ])
    append!(eq, [ z[end] - T_end[3, 4] ])


    

    f = 1.0 * f_act #  + f_R + f_p # * 1e-5 # 1e-3 * sum(var.^2)
    pop = append!([f], ineq, eq)
    println("=== 检查多项式系统中的变量 ===")
    all_vars = Set()
    temp_occurrences = Dict{String, Vector{Int}}()  # 变量名 -> 多项式索引列表

    for (i, poly) in enumerate(pop)
        vars_in_poly = variables(poly)
        union!(all_vars, vars_in_poly)
        
        # 检查当前多项式是否包含temp变量
        for var in vars_in_poly
            var_str = string(var)
            if occursin("temp", var_str)
                if !haskey(temp_occurrences, var_str)
                    temp_occurrences[var_str] = Int[]
                end
                push!(temp_occurrences[var_str], i)
            end
        end
    end

    println("总共发现 $(length(all_vars)) 个变量")
    if !isempty(temp_occurrences)
        println("⚠️  发现以下 temp 变量:")
        for (var_name, indices) in temp_occurrences
            println("  $var_name 出现在多项式索引: $indices")
        end
        println("\n提示：请检查上述多项式索引对应的是哪个约束/目标函数")
    else
        println("✅ 未发现 temp 变量")
    end


    eq_len = length(eq)
    order = 2
    
    time_start = time()
    opt,sol,data = cs_tssos_first(pop, var, order, numeq=eq_len, CS="NC", TS=false, MomentOne=false, solution=true, QUIET=false);
    time_end = time()
    println("求解完成")
    ## the sparse moment matrix

    elapsed = time_end - time_start


    # 1. 解（sol）：展平嵌套向量
    if isa(sol, Vector{Vector{Float64}}) && !isempty(sol)
        sol_flat = reduce(vcat, sol)  # 将[[c1,s1],[c2,s2],...]展平为[c1,s1,c2,s2,...]
    else
        sol_flat = sol
    end


    # ---------------------- 提取并打印关节角度对比 ----------------------
    if sol_flat !== nothing && length(sol_flat) >= 2*dof
        println("" * "="^60)
        println("PUMA机械臂 IK 求解完成 (DOF=$dof)")

        
        # 计算各变量的起始和结束索引
        r_size = (dof + 1) * 9  # R的总元素数
        c_start = r_size + 1
        c_end = r_size + dof
        s_start = c_end + 1
        s_end = c_end + dof

        # 提取关节的cosθ和sinθ（关键修正！）
        c_sol = sol_flat[c_start:c_end]
        s_sol = sol_flat[s_start:s_end]

        # 计算求解的关节角度（弧度→度）
        θ_sol_rad = atan.(s_sol, c_sol)  # 利用atan2计算角度（正确象限）
        θ_sol_deg = rad2deg.(θ_sol_rad)
        
        # 打印真实与求解的关节角度对比（带误差）
        println("--- 关节角度对比 ---")
        println("关节ID\t真实弧度\t求解弧度\t弧度误差\t真实度\t求解度\t角度误差")
        for i in 1:dof
            real_rad = theta_list[i]
            real_deg = rad2deg(real_rad)
            sol_rad = θ_sol_rad[i]
            sol_deg = θ_sol_deg[i]
            err_rad = abs(sol_rad - real_rad)
            err_deg = abs(sol_deg - real_deg)
            println("$i\t$(round(real_rad; digits=6))\t$(round(sol_rad; digits=6))\t$(round(err_rad; digits=6))\t$(round(real_deg; digits=2))\t$(round(sol_deg; digits=2))\t$(round(err_deg; digits=2))")
        end

        T_end_true = Matrix(1.0I, 4, 4)
        for k = 1:dof
            Act = JointSE3(cos(θ_sol_rad[k]), sin(θ_sol_rad[k]), x_bar[k], y_bar[k], z_bar[k])
            T_end_true = T_end_true * Act * T_list[k, :, :]
        end

        println("最终位姿误差（位置，单位m）：")
        pos_err = norm(T_end_true[1:3,4] - T_end[1:3,4])
        println(round(pos_err; digits=6))   
        println("最终位姿误差（旋转，单位rad）：")
        R_err = T_end_true[1:3,1:3]' * T_end[1:3,1:3]
        angle_err = acos( clamp( (tr(R_err) - 1) / 2, -1.0, 1.0) )
        println(round(angle_err; digits=6)) 
        println("--- 最终位姿 ---")
        println(round.(T_end_true; digits=6))
        println("求解的最终位姿：")
        println(round.(T_end; digits=6))
 
    end
            moment = []
    for k = 1:length(data.moment)
        append!(moment, [convert(Matrix{Float64}, data.moment[k])]) # data.Mmatrix[k])
    end
    log = Dict("sol" => sol, "dof" => dof, "moment" => moment, "elapsed" => elapsed, "Tg" => T_end,
        "T" => T_list, "Th" => theta_list, "xb"=>x_bar, "yb"=>y_bar, "zb"=>z_bar, "flag"=>data.flag)
    


    
    
    
    return log
end
for dof = [6] # , 7, 10, 15, 20, 25, 30, 40]
    for id = 1:1 # 50
        log = batch_test(dof)
        file_name = "log_" * string(dof) * "_" * string(id) * ".mat"
        matwrite(file_name, log)
    end
end