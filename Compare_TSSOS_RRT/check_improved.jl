using Serialization

data = deserialize("results/hybrid_improved_result.jld")
q = data["q_joints"]

println("========== Improved Hybrid Method Results ==========")
println("Joint angles (deg):")
display(rad2deg.(q))

println("\nJoint diffs (deg):")
diffs = diff(rad2deg.(q), dims=1)
display(diffs)

println("\nMax joint change per joint:")
for k in 1:3
    println("  J$k: $(maximum(abs.(diffs[:,k]))) deg")
end
println("Overall max: $(maximum(abs.(diffs))) deg")
println("===================================================")
