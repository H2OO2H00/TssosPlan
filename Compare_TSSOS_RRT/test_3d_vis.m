function test_3d_vis()
    % 测试三维可视化
    this_dir = fileparts(mfilename('fullpath'));
    cd(this_dir);
    
    f_spot = fullfile(this_dir, 'results', 'spot_result.mat');
    
    if ~isfile(f_spot)
        error('缺少 %s', f_spot);
    end
    
    spot_data = load(f_spot);
    
    joint_nodes = spot_data.joint_nodes;
    obstacles = spot_data.obstacles;
    
    fprintf('数据维度: joint_nodes = %dx%dx%d\n', size(joint_nodes));
    fprintf('关节数量: %d\n', size(joint_nodes, 2));
    fprintf('时间步数: %d\n', size(joint_nodes, 1));
    
    % 检查Z坐标范围
    z_vals = joint_nodes(:,:,3);
    fprintf('Z坐标范围: [%.4f, %.4f]\n', min(z_vals(:)), max(z_vals(:)));
    
    % 创建三维可视化
    figure('Position', [100, 100, 1000, 800]);
    
    % 绘制障碍物
    if ~isempty(obstacles)
        for obs_idx = 1:length(obstacles)
            obs = obstacles{obs_idx};
            [xs, ys, zs] = sphere(30);
            surf(xs * obs.radius + obs.center(1), ...
                 ys * obs.radius + obs.center(2), ...
                 zs * obs.radius + obs.center(3), ...
                 'FaceAlpha', 0.3, 'EdgeColor', 'r', 'FaceColor', 'r');
            hold on;
        end
    end
    
    % 绘制所有时间步的机械臂
    for t = 1:size(joint_nodes, 1)
        nodes = squeeze(joint_nodes(t, :, :));
        plot3(nodes(:,1), nodes(:,2), nodes(:,3), 'b-', 'LineWidth', 1, 'Color', [0.5*(t/size(joint_nodes,1)) 0.5 0.5]);
        hold on;
    end
    
    % 绘制末端轨迹
    ee_pos = squeeze(joint_nodes(:, end, :));
    plot3(ee_pos(:,1), ee_pos(:,2), ee_pos(:,3), 'm.-', 'LineWidth', 2, 'MarkerSize', 8);
    plot3(ee_pos(1,1), ee_pos(1,2), ee_pos(1,3), 'go', 'MarkerSize', 12, 'LineWidth', 2);
    plot3(ee_pos(end,1), ee_pos(end,2), ee_pos(end,3), 'rx', 'MarkerSize', 12, 'LineWidth', 2);
    
    xlabel('X (m)');
    ylabel('Y (m)');
    zlabel('Z (m)');
    title('3D Robot Trajectory with Obstacle Avoidance');
    legend('Obstacle', 'Robot Links', 'EE Path', 'Start', 'Goal', 'Location', 'best');
    grid on;
    view(3);
    axis equal;
    
    % 设置视角以更好地展示三维效果
    view([45, 30]);
    
    saveas(gcf, fullfile(this_dir, 'results', '3d_test.png'));
    fprintf('测试图已保存\n');
end
