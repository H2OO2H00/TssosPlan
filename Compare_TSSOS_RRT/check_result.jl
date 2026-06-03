using MAT, LinearAlgebra

d = matread("results/spot_result.mat")

println("=== Result Data ===")
println("p_base shape: ", size(d["p_base"]))
println("First 5 rows of p_base:")
display(d["p_base"][1:min(5, end), :])
println()

println("Obstacles:")
for obs in d["obstacles"]
    println("  center: ", obs["center"], ", radius: ", obs["radius"])
end

println()
println("q_joints shape: ", size(d["q_joints"]))
println("First 5 rows of q_joints:")
display(d["q_joints"][1:min(5, end), :])
println()
println("Last row of q_joints (final joint angles):")
display(d["q_joints"][end, :])

println()
println("joint_nodes shape: ", size(d["joint_nodes"]))
println("Last time step joint positions (should reach target [2.0, 0.5, 0.3]):")
display(d["joint_nodes"][end, :, :])

println()
println("End effector position (last joint):")
ee_pos = d["joint_nodes"][end, end, :]
display(ee_pos)

println()
println("=== Obstacle Distance Analysis ===")
p = d["p_base"]
for obs in d["obstacles"]
    min_dist = Inf
    for i in 1:size(p,1)
        dist = norm(p[i,:] - obs["center"])
        min_dist = min(min_dist, dist)
    end
    println("Obstacle at ", obs["center"], " (radius: ", obs["radius"], ")")
    println("  Min distance from base: ", min_dist)
    println("  Clearance: ", min_dist - obs["radius"])
end

println()
println("=== Base path bounds ===")
println("X: [", minimum(p[:,1]), ", ", maximum(p[:,1]), "]")
println("Y: [", minimum(p[:,2]), ", ", maximum(p[:,2]), "]")
println("Z: [", minimum(p[:,3]), ", ", maximum(p[:,3]), "]")
