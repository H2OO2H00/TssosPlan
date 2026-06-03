# 运行 TSSOS 规划 (plan.jl)，结果保存到 Compare_TSSOS_RRT/results/tssos_result.mat

using MAT

const ROOT = dirname(@__DIR__)
const PLAN_SRC = joinpath(ROOT, "TOSS_NEW", "plan.jl")
const OUT_DIR = joinpath(@__DIR__, "results")

include(PLAN_SRC)

cfg_S = 0.1
Time_steps = 20

mkpath(OUT_DIR)

println("\n>>> Running TSSOS (plan.jl, Time=$Time_steps) ...")
log_data = batch_test_fixed(Time_steps)

out_file = joinpath(OUT_DIR, "tssos_result.mat")
matwrite(out_file, log_data)

println("TSSOS done. success=$(log_data["success"]), elapsed=$(round(log_data["elapsed"], digits=2)) s")
println("Saved -> $out_file")
