# run_hybrid_improved.jl
# 运行改进的GCS + TSSOS混合方法

include("../TOSS_NEW/plan_hybrid_improved.jl")

println("\n========== GCS + TSSOS Hybrid Method (IMPROVED) ==========\n")

# Step 1: GCS
println("Step 1: Running GCS for base path planning...")
gcs_file = "results/gcs_result.mat"
if !isfile(gcs_file)
    println("  GCS result not found, running GCS...")
    include("gcs/run_gcs_hybrid.jl")
else
    println("  Base path loaded from: $gcs_file")
end

# Step 2: Improved TSSOS
println("\nStep 2: Running IMPROVED TSSOS for joint trajectory optimization...")

using MAT
gcs_data = matread(gcs_file)
base_path = gcs_data["traj"]
println("  Time steps: $(size(base_path, 1))")

output_file = "results/hybrid_improved_result.jld"
success, elapsed = plan_hybrid_improved(base_path, output_file)

println("\n========== Improved Hybrid Method Complete ==========")
