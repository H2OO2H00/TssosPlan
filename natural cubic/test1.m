% 测试代码
function testBiDirectionalRRT()
    fprintf('=== BiDirectionalRRT算法测试与可视化 ===\n');
    
    % 1. 初始化系统参数
    fprintf('1. 初始化系统参数...\n');
    sat_mass = 60.0;       % 卫星质量 (kg)
    sat_inertia = 1.875;   % 卫星惯量 (kg·m²)
    dof = 2;               % 机械臂自由度
    joint_lims = deg2rad([-150, 150; -170, 150]); % 关节限制 (弧度)
    fprintf('   卫星质量: %.1f kg, 惯量: %.3f kg·m²\n', sat_mass, sat_inertia);
    fprintf('   机械臂自由度: %d\n', dof);
    fprintf('   关节限制: [%.1f°, %.1f°], [%.1f°, %.1f°]\n', ...
        rad2deg(joint_lims(1,1)), rad2deg(joint_lims(1,2)), ...
        rad2deg(joint_lims(2,1)), rad2deg(joint_lims(2,2)));
    
    % 2. 创建BiDirectionalRRT规划器
    fprintf('2. 创建BiDirectionalRRT规划器...\n');
    obstacles = []; % 无障碍物
    link_lengths = [0.5, 0.4]; % 连杆长度
    link_masses = [3.0, 2.0];  % 连杆质量
    
    rrt = BiDirectionalRRT2(sat_mass, sat_inertia, dof, joint_lims, obstacles, link_lengths, link_masses);
    fprintf('   规划器创建成功，状态维度: %d\n', rrt.state_dim);
    
    % 3. 设置初始和目标状态
    fprintf('3. 设置初始和目标状态...\n');
    % 初始状态: [ω_s=0.0, θ1=100.0°, θ2=0.4°, Θ_s=0.0°]
    theta1_init = deg2rad(100.0);
    theta2_init = deg2rad(0.4);
    x_init = [0.0; 0.0; 0.0; theta1_init; theta2_init; deg2rad(0.0)];
    
    % 目标状态: [ω_s=0.0, θ1=7.8°, θ2=-87.1°, Θ_s=20.0°]
    theta1_goal = deg2rad(7.8);
    theta2_goal = deg2rad(-87.1);
    x_goal = [0.0; 0.0; 0.0; theta1_goal; theta2_goal; deg2rad(20.0)];
    
    fprintf('   初始状态: [ω_s=%.1f, θ1=%.1f°, θ2=%.1f°, Θ_s=%.1f°]\n', ...
        x_init(1), rad2deg(x_init(4)), rad2deg(x_init(5)), rad2deg(x_init(6)));
    fprintf('   目标状态: [ω_s=%.1f, θ1=%.1f°, θ2=%.1f°, Θ_s=%.1f°]\n', ...
        x_goal(1), rad2deg(x_goal(4)), rad2deg(x_goal(5)), rad2deg(x_goal(6)));
    
    % 4. 开始双向RRT轨迹规划
    fprintf('4. 开始双向RRT轨迹规划...\n');
    [traj, control, success] = rrt.buildBiRRT(x_init, x_goal);
    
    % 5. 输出结果
    fprintf('5. 输出结果...\n');
    if success
        fprintf('   轨迹规划成功！轨迹点数: %d\n', size(traj, 2));
    else
        fprintf('   轨迹规划失败\n');
    end
    
    % 6. 生成可视化结果
    fprintf('6. 生成可视化结果...\n');
    if success && ~isempty(traj)
        fprintf('   轨迹可视化:\n');
        % 简化的可视化
        figure;
        plot(traj(4,:), traj(5,:), 'b-o', 'LineWidth', 2);
        hold on;
        plot(x_init(4), x_init(5), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
        plot(x_goal(4), x_goal(5), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
        xlabel('关节1角度 (rad)');
        ylabel('关节2角度 (rad)');
        title('机械臂关节空间轨迹');
        legend('轨迹', '起始点', '目标点');
        grid on;
    else
        fprintf('   无有效轨迹可可视化\n');
    end
    
    fprintf('=== 测试完成 ===\n');
end


