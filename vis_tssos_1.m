% =========================================================================
% Space Robot Trajectory Visualization (TSSOS Polynomial)
% =========================================================================
clear; clc; close all;

% 1. 定义系数矩阵 (直接来自 Julia TSSOS 的输出)
% 每一行代表 x, y, z
% 每一列代表 t^0, t^1, t^2, t^3 的系数
C_sol = [
     1.69941e-32, -0.168421,  0.391538,   0.776883;
    -4.88115e-34,  0.291204,  0.338671,   0.370126;
    -2.57086e-33,  0.845331,  0.274934,  -0.120265
];

% 2. 定义环境 (障碍物)
obs_center = [0.5, 0.5, 0.5];
obs_radius = 0.2;

% 3. 生成轨迹数据
% t 从 0 到 1
num_points = 100;
t = linspace(0, 1, num_points);

% 使用矩阵运算一次性计算所有点
% P(t) = c0 + c1*t + c2*t^2 + c3*t^3
% T_mat 是一个 4 x N 的矩阵
T_mat = [ones(size(t)); t; t.^2; t.^3];

% P 是 3 x N 的轨迹点矩阵
P = C_sol * T_mat;
traj_x = P(1, :);
traj_y = P(2, :);
traj_z = P(3, :);

% =========================================================================
% 4. 绘图与动画
% =========================================================================
figure('Color', 'w', 'Name', 'TSSOS Trajectory Result');
hold on; grid on; axis equal;
view(3); % 设置 3D 视角

% --- A. 绘制障碍物 (半透明球体) ---
[sx, sy, sz] = sphere(30); % 生成单位球网格
surf(sx*obs_radius + obs_center(1), ...
     sy*obs_radius + obs_center(2), ...
     sz*obs_radius + obs_center(3), ...
     'FaceColor', [1 0.5 0], 'EdgeColor', 'none', 'FaceAlpha', 0.3);

% --- B. 绘制参考要素 ---
% 起点
plot3(traj_x(1), traj_y(1), traj_z(1), 'go', 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Start');
% 终点
plot3(traj_x(end), traj_y(end), traj_z(end), 'rx', 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Goal');
% 障碍物中心
plot3(obs_center(1), obs_center(2), obs_center(3), 'k+', 'DisplayName', 'Obs Center');

% --- C. 绘制完整轨迹线 ---
plot3(traj_x, traj_y, traj_z, 'b-', 'LineWidth', 2, 'DisplayName', 'Optimized Path');

% 设置坐标轴
xlabel('X [m]'); ylabel('Y [m]'); zlabel('Z [m]');
title('Continuous Polynomial Trajectory (TSSOS)');
legend('show', 'Location', 'best');
xlim([-0.2 1.2]); ylim([-0.2 1.2]); zlim([-0.2 1.2]);

% --- D. 动画演示 (Moving Point) ---
head = plot3(traj_x(1), traj_y(1), traj_z(1), 'mo', 'MarkerFaceColor', 'm', 'MarkerSize', 6);
trail = plot3(traj_x(1), traj_y(1), traj_z(1), 'm-', 'LineWidth', 1);

disp('Press any key to start animation...');
pause; % 等待按键

for k = 1:num_points
    % 更新点的位置
    set(head, 'XData', traj_x(k), 'YData', traj_y(k), 'ZData', traj_z(k));
    % 更新轨迹尾迹
    set(trail, 'XData', traj_x(1:k), 'YData', traj_y(1:k), 'ZData', traj_z(1:k));
    
    % 计算并显示当前距离障碍物的距离
    curr_pos = [traj_x(k); traj_y(k); traj_z(k)];
    dist = norm(curr_pos - obs_center') - obs_radius;
    title(sprintf('Time: %.2f | Dist to Obs Surface: %.3f m', t(k), dist));
    
    % 简单的碰撞检测变色
    if dist < 0
        set(head, 'MarkerFaceColor', 'r'); % 碰撞变红
    else
        set(head, 'MarkerFaceColor', 'm');
    end
    
    drawnow;
    pause(0.02); % 控制播放速度
end

disp('Animation Done.');

% =========================================================================
% 5. 最小距离验证
% =========================================================================
dists = sqrt(sum((P - obs_center').^2, 1)) - obs_radius;
min_dist = min(dists);
fprintf('\n--- Safety Verification ---\n');
fprintf('Minimum distance to obstacle surface: %.4f m\n', min_dist);
if min_dist > 0
    fprintf('Result: SAFE (No Collision)\n');
else
    fprintf('Result: COLLISION DETECTED\n');
end