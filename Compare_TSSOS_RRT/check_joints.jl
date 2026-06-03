using MAT

function check_joints()
    result_file = joinpath("results", "spot_result.mat")
    
    if !isfile(result_file)
        error("Result file not found: $result_file")
    end
    
    data = matread(result_file)
    
    q_joints = data["q_joints"]
    T = size(q_joints, 1)
    
    println("="^60)
    println("Joint Angle Analysis")
    println("="^60)
    println("Number of time steps: $T")
    println()
    
    println("Joint angles (degrees):")
    println("Time\tJ1\t\tJ2\t\tJ3")
    println("-"^60)
    
    for t in 1:T
        j1 = rad2deg(q_joints[t, 1])
        j2 = rad2deg(q_joints[t, 2])
        j3 = rad2deg(q_joints[t, 3])
        println("$t\t$(round(j1, digits=2))\t$(round(j2, digits=2))\t$(round(j3, digits=2))")
    end
    
    println()
    println("Joint angle changes (degrees per step):")
    println("Time\tJ1\t\tJ2\t\tJ3")
    println("-"^60)
    
    for t in 1:T-1
        dj1 = rad2deg(q_joints[t+1, 1] - q_joints[t, 1])
        dj2 = rad2deg(q_joints[t+1, 2] - q_joints[t, 2])
        dj3 = rad2deg(q_joints[t+1, 3] - q_joints[t, 3])
        println("$t\t$(round(dj1, digits=2))\t$(round(dj2, digits=2))\t$(round(dj3, digits=2))")
    end
    
    println()
    println("Maximum changes:")
    dq = diff(q_joints, dims=1)
    println("J1: max = $(round(maximum(abs.(dq[:,1])) * 180/π, digits=2)) deg")
    println("J2: max = $(round(maximum(abs.(dq[:,2])) * 180/π, digits=2)) deg")
    println("J3: max = $(round(maximum(abs.(dq[:,3])) * 180/π, digits=2)) deg")
    
    println()
    println("Check if trajectory is linear:")
    for j in 1:3
        dq_j = diff(q_joints[:, j])
        ddq_j = diff(dq_j)
        max_accel = maximum(abs.(ddq_j)) * 180/π
        println("J$j: max acceleration = $(round(max_accel, digits=4)) deg/step²")
        if max_accel > 0.1
            println("     -> Non-linear trajectory detected!")
        else
            println("     -> Approximately linear")
        end
    end
end

check_joints()