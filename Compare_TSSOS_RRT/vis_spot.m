function vis_spot()
%VIS_SPOT 可视化 SO(3)×R³ + Partial TS 轨迹规划结果（固定基座）

    this_dir = fileparts(mfilename('fullpath'));
    cd(this_dir);
    
    addpath(this_dir);
    addpath(fullfile(this_dir, 'gcs'));
    
    cfg = config_shared();
    
    fprintf('\n========== Joint-Only Trajectory Planning Visualization ==========\n');
    
    f_spot = fullfile(cfg.result_dir, 'spot_result.mat');
    
    if ~isfile(f_spot)
        error('缺少 %s，请先运行 plan_spot.jl', f_spot);
    end
    
    fprintf('Loading SPOT data...\n');
    spot_data = load(f_spot);
    
    if ~spot_data.success
        error('SPOT 求解失败');
    end
    
    % 提取数据（固定基座模型）
    q_joints = spot_data.q_joints;  % 关节角度
    joint_nodes = spot_data.joint_nodes;  % 连杆端点坐标
    obstacles = spot_data.obstacles;
    collision_free = spot_data.collision_free;
    min_clearance = spot_data.min_clearance;
    elapsed = spot_data.elapsed;
    obj_val = spot_data.obj_val;
    
    fprintf('\n================================================================================\n');
    fprintf('  Joint-Only Trajectory Planning Results\n');
    fprintf('================================================================================\n');
    fprintf('%-20s | %-12s\n', 'Metric', 'Value');
    fprintf('%-20s | %-12s\n', '--------------------', '------------');
    fprintf('%-20s | %-12s\n', 'Success', string(spot_data.success));
    fprintf('%-20s | %-12.2f\n', 'Solver Time (s)', elapsed);
    fprintf('%-20s | %-12.6f\n', 'Objective Value', obj_val);
    fprintf('%-20s | %-12s\n', 'Collision Free', string(collision_free));
    fprintf('%-20s | %-12.4e\n', 'Min Clearance (m)', min_clearance);
    fprintf('================================================================================\n');
    
    % 计算指标
    m = compute_metrics_spot(q_joints, joint_nodes);
    
    fprintf('\nMetrics:\n');
    fprintf('  EE Path Length: %.4f m\n', m.ee_path);
    fprintf('  Joint Smoothness: %.2e\n', m.joint_smoothness);
    fprintf('  Joint Acceleration: %.2e\n', m.joint_acceleration);
    
    % 可视化
    visualize_spot(q_joints, joint_nodes, obstacles, collision_free, elapsed, m);
    
    saveas(gcf, fullfile(cfg.result_dir, 'spot_result.png'));
    fprintf('Figure saved -> %s\n', fullfile(cfg.result_dir, 'spot_result.png'));
end

function m = compute_metrics_spot(q_joints, joint_nodes)
    m = struct();
    
    % 末端执行器路径长度（一阶差分）
    ee_pos = squeeze(joint_nodes(:, end, :));
    m.ee_path = sum(sqrt(sum(diff(ee_pos).^2, 2)));
    
    % 关节光滑性（一阶差分的变化）
    if size(q_joints, 1) > 2
        dq = diff(q_joints);
        dq_diff = diff(dq);
        m.joint_smoothness = mean(sqrt(sum(dq_diff.^2, 2)));
    else
        m.joint_smoothness = 0;
    end
    
    % 关节加速度（二阶差分）
    if size(q_joints, 1) > 3
        ddq = diff(q_joints, 2);
        m.joint_acceleration = mean(sqrt(sum(ddq.^2, 2)));
    else
        m.joint_acceleration = 0;
    end
end

function visualize_spot(q_joints, joint_nodes, obstacles, collision_free, elapsed, m)
    figure('Position', [100, 100, 1200, 800]);
    
    % 1. 末端执行器轨迹
    subplot(2, 3, 1);
    hold on;
    
    % 绘制障碍物
    if ~isempty(obstacles)
        for obs_idx = 1:length(obstacles)
            obs = obstacles{obs_idx};
            [xs, ys, zs] = sphere(20);
            surf(xs * obs.radius + obs.center(1), ...
                 ys * obs.radius + obs.center(2), ...
                 zs * obs.radius + obs.center(3), ...
                 'FaceAlpha', 0.3, 'EdgeColor', 'r');
        end
    end
    
    % 绘制末端轨迹
    ee_pos = squeeze(joint_nodes(:, end, :));
    plot3(ee_pos(:,1), ee_pos(:,2), ee_pos(:,3), 'm.-', 'LineWidth', 2, 'MarkerSize', 8);
    
    plot3(ee_pos(1,1), ee_pos(1,2), ee_pos(1,3), 'go', 'MarkerSize', 12, 'LineWidth', 2);
    plot3(ee_pos(end,1), ee_pos(end,2), ee_pos(end,3), 'rx', 'MarkerSize', 12, 'LineWidth', 2);
    
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('End-Effector Trajectory');
    legend('Obstacles', 'EE Path', 'Start', 'Goal', 'Location', 'best');
    grid on;
    view(3);
    axis equal;
    hold off;
    
    % 2. 机械臂构型动画快照
    subplot(2, 3, 2);
    hold on;
    
    % 绘制障碍物
    if ~isempty(obstacles)
        for obs_idx = 1:length(obstacles)
            obs = obstacles{obs_idx};
            [xs, ys, zs] = sphere(20);
            surf(xs * obs.radius + obs.center(1), ...
                 ys * obs.radius + obs.center(2), ...
                 zs * obs.radius + obs.center(3), ...
                 'FaceAlpha', 0.3, 'EdgeColor', 'r');
        end
    end
    
    % 绘制多个时间步的机械臂构型
    time_steps = round(linspace(1, size(joint_nodes, 1), 5));
    colors = ['r', 'g', 'b', 'm', 'c'];
    
    for i = 1:length(time_steps)
        t = time_steps(i);
        nodes = squeeze(joint_nodes(t, :, :));
        plot3(nodes(:,1), nodes(:,2), nodes(:,3), [colors(i) '-'], 'LineWidth', 2);
        plot3(nodes(:,1), nodes(:,2), nodes(:,3), [colors(i) 'o'], 'MarkerSize', 6);
    end
    
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('Robot Configurations');
    legend('Time 1', 'Time 2', 'Time 3', 'Time 4', 'Time 5', 'Location', 'best');
    grid on;
    view(3);
    axis equal;
    hold off;
    
    % 3. 机械臂运动动画
    subplot(2, 3, 3);
    hold on;
    
    % 绘制障碍物
    if ~isempty(obstacles)
        for obs_idx = 1:length(obstacles)
            obs = obstacles{obs_idx};
            [xs, ys, zs] = sphere(20);
            surf(xs * obs.radius + obs.center(1), ...
                 ys * obs.radius + obs.center(2), ...
                 zs * obs.radius + obs.center(3), ...
                 'FaceAlpha', 0.3, 'EdgeColor', 'r');
        end
    end
    
    % 绘制起点和终点位置
    ee_pos = squeeze(joint_nodes(:, end, :));
    plot3(ee_pos(1,1), ee_pos(1,2), ee_pos(1,3), 'go', 'MarkerSize', 12, 'LineWidth', 2);
    plot3(ee_pos(end,1), ee_pos(end,2), ee_pos(end,3), 'rx', 'MarkerSize', 12, 'LineWidth', 2);
    
    % 绘制初始构型
    nodes = squeeze(joint_nodes(1, :, :));
    h_robot = plot3(nodes(:,1), nodes(:,2), nodes(:,3), 'b-', 'LineWidth', 3);
    h_joints = plot3(nodes(:,1), nodes(:,2), nodes(:,3), 'bo', 'MarkerSize', 8);
    
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('Robot Motion Animation');
    legend('Obstacles', 'Start', 'Goal', 'Location', 'best');
    grid on;
    view(3);
    axis equal;
    
    % 动画
    for t = 1:size(joint_nodes, 1)
        nodes = squeeze(joint_nodes(t, :, :));
        set(h_robot, 'XData', nodes(:,1), 'YData', nodes(:,2), 'ZData', nodes(:,3));
        set(h_joints, 'XData', nodes(:,1), 'YData', nodes(:,2), 'ZData', nodes(:,3));
        drawnow;
        pause(0.1);
    end
    hold off;
    
    % 4. 关节角度轨迹
    subplot(2, 3, 4);
    hold on;
    plot(q_joints(:,1), 'r-', 'LineWidth', 1.5);
    plot(q_joints(:,2), 'g-', 'LineWidth', 1.5);
    plot(q_joints(:,3), 'b-', 'LineWidth', 1.5);
    xlabel('Time Step'); ylabel('Joint Angle (rad)');
    title('Joint Angle Trajectories');
    legend('J1', 'J2', 'J3', 'Location', 'best');
    grid on;
    hold off;
    
    % 5. 关节角速度（一阶差分）
    subplot(2, 3, 5);
    hold on;
    dq = diff(q_joints);
    plot(dq(:,1), 'r-', 'LineWidth', 1.5);
    plot(dq(:,2), 'g-', 'LineWidth', 1.5);
    plot(dq(:,3), 'b-', 'LineWidth', 1.5);
    xlabel('Time Step'); ylabel('Joint Velocity (rad)');
    title('Joint Velocity');
    legend('J1', 'J2', 'J3', 'Location', 'best');
    grid on;
    hold off;
    
    % 6. 关节角加速度（二阶差分）
    subplot(2, 3, 6);
    hold on;
    ddq = diff(q_joints, 2);
    plot(ddq(:,1), 'r-', 'LineWidth', 1.5);
    plot(ddq(:,2), 'g-', 'LineWidth', 1.5);
    plot(ddq(:,3), 'b-', 'LineWidth', 1.5);
    xlabel('Time Step'); ylabel('Joint Acceleration (rad)');
    title('Joint Acceleration');
    legend('J1', 'J2', 'J3', 'Location', 'best');
    grid on;
    hold off;
    
    sgtitle(sprintf('Joint-Only Trajectory Results (Time: %.2f s, Collision: %s)', ...
        elapsed, string(collision_free)), 'FontSize', 14, 'FontWeight', 'bold');
end