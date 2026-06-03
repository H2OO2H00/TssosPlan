# GCS + TSSOS 混合方法
# Step 1: GCS优化基座路径 (MATLAB)
# Step 2: TSSOS优化关节轨迹 (Julia, 固定基座路径)

using MAT

const ROOT = dirname(@__DIR__)
const PLAN_SRC = joinpath(ROOT, "TOSS_NEW", "plan_hybrid.jl")
const OUT_DIR = joinpath(@__DIR__, "results")

mkpath(OUT_DIR)

println("\n========== GCS + TSSOS Hybrid Method ==========")

# Step 1: 运行GCS (通过MATLAB)
println("\nStep 1: Running GCS for base path planning...")
gcs_result_file = joinpath(OUT_DIR, "gcs_base_path.mat")

# 检查GCS结果是否存在
if !isfile(gcs_result_file)
    println("ERROR: GCS result not found: $gcs_result_file")
    println("Please run GCS first: matlab -batch \"run_gcs_hybrid\"")
    exit(1)
end

# 加载GCS基座路径
gcs_data = matread(gcs_result_file)
base_path = gcs_data["base_traj"]  # GCS保存的变量名是base_traj
gcs_time = gcs_data["gcs_time"]

println("  Base path loaded: $(size(base_path, 1)) waypoints")
println("  GCS time: $(round(gcs_time, digits=2)) s")

# Step 2: 运行TSSOS (固定基座路径)
println("\nStep 2: Running TSSOS for joint trajectory optimization...")
include(PLAN_SRC)

Time_steps = size(base_path, 1)

println("  Time steps: $Time_steps")
println("  Calling TSSOS...")

log_data = batch_test_hybrid(base_path)

# 合并结果
total_time = gcs_time + log_data["elapsed"]

println("\n========== Hybrid Method Results ==========")
println("  GCS time: $(round(gcs_time, digits=2)) s")
println("  TSSOS time: $(round(log_data["elapsed"], digits=2)) s")
println("  Total time: $(round(total_time, digits=2)) s")
println("  Success: $(log_data["success"])")

# 保存结果
out_file = joinpath(OUT_DIR, "hybrid_result.mat")
log_data["gcs_time"] = gcs_time
log_data["total_time"] = total_time
log_data["base_path"] = base_path
matwrite(out_file, log_data)

println("\nSaved -> $out_file")
