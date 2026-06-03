using DynamicPolynomials
using TSSOS
using LinearAlgebra
using Printf

# ==========================================
# 基于多项式系数的轨迹规划 (TSSOS) - 类型修复版
# ==========================================

function solve_polynomial_trajectory()
    println("="^60)
    println("Step 1: Setting up Polynomial Optimization...")

    # 1. 定义参数
    d = 3                # 轨迹阶数 (3阶 = Cubic spline)
    N_checks = 20        # 避障检查点的数量
    
    # 障碍物设定 (球体)
    obs_center = [0.5, 0.5, 0.5]
    obs_radius = 0.2
    safe_margin = 0.05   # 额外安全余量
    min_dist_sq = (obs_radius + safe_margin)^2
    
    # 起点和终点
    p_start = [0.0, 0.0, 0.0]
    p_end   = [1.0, 1.0, 1.0]

    # 2. 定义优化变量：多项式系数 C
    @polyvar C[1:3, 1:d+1] 
    
    # 展平变量列表
    all_vars = vec(C)

    # 3. 初始化约束数组
    ineq_cons = Vector{Any}() 
    eq_cons   = Vector{Any}() 

    println("Step 2: Building Constraints...")

    # --- A. 边界约束 (Start & Goal) ---
    for i in 1:3
        # t=0
        push!(eq_cons, C[i,1] - p_start[i])
    end

    for i in 1:3
        # t=1
        pos_at_1 = sum(C[i, k] for k in 1:d+1)
        push!(eq_cons, pos_at_1 - p_end[i])
    end

    # --- B. 避障约束 (Dense Sampling) ---
    time_steps = range(0, 1, length=N_checks)
    
    for t_val in time_steps
        t_float = Float64(t_val)
        pos_t = [sum(C[i, k] * t_float^(k-1) for k in 1:d+1) for i in 1:3]
        dist_sq_poly = sum((pos_t[i] - obs_center[i])^2 for i in 1:3)
        push!(ineq_cons, dist_sq_poly - min_dist_sq)
    end

    # --- C. 目标函数 ---
    obj_poly = sum(C[i, k]^2 for i in 1:3, k in 1:d+1)

    println("Constraints Count: Eq=$(length(eq_cons)), Ineq=$(length(ineq_cons))")
    println("Step 3: Solving via TSSOS (Order 1 Relaxation)...")

    # ==========================================
    # [关键修复] 类型转换部分
    # ==========================================
    
    # 1. 先用 Any 数组收集所有多项式，避免 StackOverflow
    pop_any = Vector{Any}()
    push!(pop_any, obj_poly)
    append!(pop_any, ineq_cons)
    append!(pop_any, eq_cons)

    # 2. 获取多项式的具体类型
    # 我们通过给 obj_poly 加 1.0 来确保获取的是 Polynomial 类型，而不是 Term 或 Monomial
    # 这就像是告诉 Julia："我要这种具体的格式"
    PolyType = typeof(obj_poly + 1.0)
    
    # 3. 创建强类型数组并填充
    # 这会将所有的 Any 转换为 TSSOS 接受的 Polynomial{...}
    pop_solver = Vector{PolyType}(undef, length(pop_any))
    for i in 1:length(pop_any)
        pop_solver[i] = pop_any[i]
    end

    # 4. 调用求解器
    solve_order = 1 
    
    # 注意这里传入的是 pop_solver (强类型)，而不是 pop_any
    opt, sol, data = cs_tssos_first(pop_solver, all_vars, solve_order; 
                                    numeq=length(eq_cons), 
                                    TS="MD", 
                                    solution=true)

    # 5. 结果解析
    if sol !== nothing
        println("\nSUCCESS! Trajectory Optimized.")
        
        val_map = Dict(all_vars[i] => sol[i] for i in 1:length(all_vars))
        C_sol = zeros(3, d+1)
        for i in 1:3, k in 1:d+1
            C_sol[i, k] = val_map[C[i, k]]
        end
        
        println("Optimized Coefficients:")
        display(C_sol)
        
        check_t = 0.5
        pos_check = [sum(C_sol[i, k] * check_t^(k-1) for k in 1:d+1) for i in 1:3]
        dist_check = norm(pos_check - obs_center)
        println("\nMid-point (t=0.5) Position: $(round.(pos_check, digits=3))")
        println("Distance to Obstacle: $(round(dist_check, digits=3)) (Req > $(obs_radius + safe_margin))")
    else
        println("Optimization FAILED. Status: $(data.flag)")
    end
end

solve_polynomial_trajectory()