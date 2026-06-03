# 运行 SO(3)×R³ + Partial TS 轨迹规划
# 结果保存到 Compare_TSSOS_RRT/results/spot_result.mat

using MAT

const OUT_DIR = joinpath(@__DIR__, "results")
const PLAN_SRC = joinpath(@__DIR__, "plan_spot.jl")

mkpath(OUT_DIR)

# 加载规划函数
include(PLAN_SRC)

println("\n>>> Running SO(3)×R³ + Partial TS Trajectory Planning ...")

# 运行规划
log_data = plan_trajectory_spot(8, 3, S=0.1)

# 保存结果
out_file = joinpath(OUT_DIR, "spot_result.mat")
matwrite(out_file, log_data)

println("\n=== Results ===")
println("Success: $(log_data["success"])")
println("Elapsed time: $(round(log_data["elapsed"], digits=2)) s")
println("Objective value: $(log_data["obj_val"])")
if log_data["success"]
    println("Collision free: $(log_data["collision_free"])")
    println("Minimum clearance: $(log_data["min_clearance"])")
end
println("Saved -> $out_file")
