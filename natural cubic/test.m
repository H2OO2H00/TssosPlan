% 创建RRT规划器实例
rrt = FreeFloatingSpaceManipulatorRRT();

% 设置场景参数 (来自论文第5节)
rrt.satellite_mass = 60;        % kg
rrt.satellite_inertia = 1.875;  % kg·m^2
rrt.n_ver = 50000;              % 树顶点数量

% 添加障碍物 (论文中的正方形障碍物)
rrt.add_obstacle([0.895, 0.25], [0.1, 0.1], 0);

% 定义初始状态
% x = [ω_s; θ_dot; Θ_s; θ]
x_initial = [0; 0; 0; 0; 0.982; -2.608];  % [0, 0, 0, θ1, θ2]

% 定义目标状态
% 目标末端位置: [1.2, -0.1] m
% 目标卫星姿态: 20° (0.349 rad)
% 通过逆运动学计算目标关节角度
theta_target = [0.137; -1.521]; % 来自论文结果
x_final = [0; 0; 0.349; theta_target];

% 执行双向RRT规划
fprintf('开始双向RRT轨迹规划...\n');
trajectory = rrt.bidirectional_rrt(x_initial, x_final);

% 可视化结果
rrt.visualize(trajectory);

% 计算性能指标
[r_ee_final, ~] = rrt.forward_kinematics(trajectory(:,end));
fprintf('\n规划完成！\n');
fprintf('最终末端位置误差: %.4f m\n', norm(r_ee_final - [1.2; -0.1]));
fprintf('最终卫星姿态误差: %.4f deg\n', abs(trajectory(3,end) - 0.349) * 180/pi);