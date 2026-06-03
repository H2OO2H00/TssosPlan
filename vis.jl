using Plots
using LinearAlgebra

# 1. 手动输入你刚刚算出来的系数矩阵 (直接复制你的输出)
C_sol = [
  1.69941e-32  -0.168421  0.391538   0.776883;
 -4.88115e-34   0.291204  0.338671   0.370126;
 -2.57086e-33   0.845331  0.274934  -0.120265
]

# 2. 障碍物定义
obs_center = [0.5, 0.5, 0.5]
obs_radius = 0.2

# 3. 生成轨迹点用于绘图
ts = range(0, 1, length=100)
px = [sum(C_sol[1,k] * t^(k-1) for k in 1:4) for t in ts]
py = [sum(C_sol[2,k] * t^(k-1) for k in 1:4) for t in ts]
pz = [sum(C_sol[3,k] * t^(k-1) for k in 1:4) for t in ts]

# 4. 生成球体网格用于绘图
function sphere(c, r, n=20)
    u = range(0, 2π, length=n)
    v = range(0, π, length=n)
    x = c[1] .+ r * cos.(u) * sin.(v)'
    y = c[2] .+ r * sin.(u) * sin.(v)'
    z = c[3] .+ r * cos.(v)'
    return x, y, z
end
sx, sy, sz = sphere(obs_center, obs_radius)

# 5. 绘图
plotly() # 使用交互式后端 (如果在 VSCode 或 Jupyter 中)
# 或者 gr() # 如果只想要静态图

p = plot(px, py, pz, label="Optimized Path", lw=3, color=:blue, 
         xlabel="X", ylabel="Y", zlabel="Z", title="TSSOS Polynomial Trajectory")

# 画起点和终点
scatter!([px[1]], [py[1]], [pz[1]], label="Start", color=:green, markersize=5)
scatter!([px[end]], [py[end]], [pz[end]], label="Goal", color=:red, markersize=5)

# 画障碍物 (线框模式)
surface!(sx, sy, sz, color=:orange, alpha=0.3, label="Obstacle")

display(p)
println("Plot generated.")