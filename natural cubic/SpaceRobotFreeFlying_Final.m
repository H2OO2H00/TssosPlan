function SpaceRobotFreeFlying_Final
    % 初始化
    clc; clear; close all;
    
    % --- 1. 系统参数 ---
    sys.dim_base = 0.5;    
    sys.base_h_dist = 0.4; 
    sys.l1 = 0.6;          
    sys.l2 = 0.6;          
    
    % --- 2. 障碍物定义 (关键修正) ---
    % [x, y, w, h]
    obstacle = [0.8, -0.2, 0.3, 0.3]; 
    
    % --- 3. 状态定义 [x, y, th_b, th_1, th_2] ---
    % 起点：机械臂向下折叠
    q_start = [0, 0, 0, 0.982, -2.608]; 
    % 终点：基座移动并旋转，机械臂伸展
    q_goal = [1.5, 0.8, deg2rad(20), 0.1, -1.5]; 
    
    % --- 4. 算法参数 (稳健型配置) ---
    p.step_size = 0.2;      % [减小] 步长改小，防止穿墙，走得更细致
    p.max_iter = 10000;     % [增加] 迭代次数，保证有足够尝试
    p.map_limits = [-0.8, 2.5; -1.0, 1.5]; % 地图范围
    
    % --- 5. 启动前自检 (Safety Check) ---
    % 这是之前代码缺失的，导致无法判断是算法烂还是输入烂
    disp('Checking Start/Goal validity...');
    if check_collision_debug(sys, q_start, obstacle, 'Start')
        error('FATAL: Start configuration is in collision! Move obstacle or change start.');
    end
    if check_collision_debug(sys, q_goal, obstacle, 'Goal')
        error('FATAL: Goal configuration is in collision! Move obstacle or change goal.');
    end
    disp('Configuration valid. Starting Bi-RRT...');

    % --- 初始化树 ---
    TreeStart.q = q_start; TreeStart.parent = 0;
    TreeGoal.q = q_goal;   TreeGoal.parent = 0;
    
    % --- 主循环 ---
    figure(1); clf; hold on; axis equal; grid on;
    xlim(p.map_limits(1,:)); ylim(p.map_limits(2,:));
    draw_obstacle(obstacle);
    plot_robot(sys, q_start, 'g', 0.2); % 绿色半透明起点
    plot_robot(sys, q_goal, 'r', 0.2);  % 红色半透明终点
    title('Bi-directional RRT (Corrected & Robust)');
    xlabel('X [m]'); ylabel('Y [m]');
    
    found = false;
    final_path = [];
    tree_flag = 0; % 0:Extend Start, 1:Extend Goal
    
    tic;
    
    for i = 1:p.max_iter
        % 1. 采样
        % 10% 概率直接采样对方的树根（加速收敛）
        if rand < 0.1
            if tree_flag == 0, q_rand = q_goal; else, q_rand = q_start; end
        else
            rand_x = p.map_limits(1,1) + (p.map_limits(1,2)-p.map_limits(1,1)) * rand;
            rand_y = p.map_limits(2,1) + (p.map_limits(2,2)-p.map_limits(2,1)) * rand;
            rand_ang = (rand(1,3) * 2 * pi) - pi;
            q_rand = [rand_x, rand_y, rand_ang];
        end
        
        % 2. 双向扩展 (RRT-Connect)
        if tree_flag == 0
            % Start树 生长 -> 尝试连接 Goal树
            [TreeStart, q_new, s1] = rrt_extend(TreeStart, q_rand, p.step_size, sys, obstacle);
            if s1 ~= 0
                [TreeGoal, q_conn, s2] = rrt_connect(TreeGoal, q_new, p.step_size, sys, obstacle);
                if s2 == 1 % Connected!
                    found = true;
                    final_path = build_path(TreeStart, TreeGoal, size(TreeStart.q,1), size(TreeGoal.q,1));
                    break;
                end
            end
        else
            % Goal树 生长 -> 尝试连接 Start树
            [TreeGoal, q_new, s1] = rrt_extend(TreeGoal, q_rand, p.step_size, sys, obstacle);
            if s1 ~= 0
                [TreeStart, q_conn, s2] = rrt_connect(TreeStart, q_new, p.step_size, sys, obstacle);
                if s2 == 1 % Connected!
                    found = true;
                    final_path = build_path(TreeStart, TreeGoal, size(TreeStart.q,1), size(TreeGoal.q,1));
                    break;
                end
            end
        end
        
        tree_flag = ~tree_flag;
        
        if mod(i, 500) == 0
            fprintf('Iter: %d | Nodes: %d / %d\n', i, size(TreeStart.q,1), size(TreeGoal.q,1));
            drawnow limitrate;
        end
    end
    
    time_spent = toc;
    
    if found
        fprintf('SUCCESS! Path found in %.2f seconds (Iter: %d).\n', time_spent, i);
        visualize_trajectory(sys, final_path, obstacle, p.map_limits);
    else
        fprintf('FAILED. Max iterations (%d) reached.\n', p.max_iter);
    end
end

% ---------------------------------------------------------
% Core RRT Logic
% ---------------------------------------------------------

function [tree, q_new, status] = rrt_extend(tree, q_tgt, step, sys, obs)
    status = 0; % 0:Fail, 1:Advanced, 2:Reached
    [idx, q_near] = nearest_neighbor(tree, q_tgt);
    
    [q_new, valid] = steer(sys, q_near, q_tgt, step, obs);
    
    if valid
        tree.q = [tree.q; q_new];
        tree.parent = [tree.parent; idx];
        
        % 画树枝（灰色）
        plot([q_near(1), q_new(1)], [q_near(2), q_new(2)], 'Color', [0.8 0.8 0.8 0.5]);
        
        if dist_weighted(q_new, q_tgt) < 1e-3
            status = 2;
        else
            status = 1;
        end
    end
end

function [tree, q_final, status] = rrt_connect(tree, q_tgt, step, sys, obs)
    q_final = [];
    status = 0;
    while true
        [tree, q_new, s] = rrt_extend(tree, q_tgt, step, sys, obs);
        if s == 0, return; end 
        if s == 2
            q_final = q_new;
            status = 1; 
            return;
        end
    end
end

function [q_new, valid] = steer(sys, q_from, q_to, step, obs)
    vec = q_to - q_from;
    vec(3:5) = angdiff_vec(q_from(3:5), q_to(3:5)); % 处理角度跨越
    
    dst = norm(vec);
    if dst > step
        q_new = q_from + (vec / dst) * step;
    else
        q_new = q_to;
    end
    
    % 连续碰撞检测 (Continuous Collision Detection)
    valid = true;
    check_steps = 5; % 细分5步检查
    for k = 1:check_steps
        q_check = q_from + (q_new - q_from) * (k/check_steps);
        if check_collision(sys, q_check, obs)
            valid = false; return;
        end
        % 关节限位检测 (Paper limit approx: -170 to +170 deg)
        if abs(q_check(4)) > 3.0 || abs(q_check(5)) > 3.0 
             valid = false; return;
        end
    end
end

% ---------------------------------------------------------
% Geometry & Collision
% ---------------------------------------------------------

function collision = check_collision(sys, q, obs)
    % 1. 获取关键点
    nodes = get_kinematics(sys, q); % [Base, J1, J2, EE]
    
    % 2. 检查基座 (4个角)
    base_corners = get_corners(nodes(:,1), q(3), sys.dim_base, sys.dim_base);
    if rect_collision(base_corners, obs), collision = true; return; end
    
    % 3. 检查连杆 (Line-Box Intersection Test)
    % Link 1
    if segment_box_collision(nodes(:,2), nodes(:,3), obs), collision = true; return; end
    % Link 2
    if segment_box_collision(nodes(:,3), nodes(:,4), obs), collision = true; return; end
    
    collision = false;
end

function hit = check_collision_debug(sys, q, obs, name)
    hit = check_collision(sys, q, obs);
    if hit
        fprintf('Debug: %s configuration is hitting the obstacle.\n', name);
        nodes = get_kinematics(sys, q);
        % 这里可以打印具体坐标排查
    end
end

function hit = segment_box_collision(p1, p2, box)
    % 简单的采样法检测线段与矩形碰撞 (采样数=10)
    % 比纯数学公式简单且对RRT足够有效
    hit = false;
    vec = p2 - p1;
    samples = 10;
    for i=0:samples
        pt = p1 + vec * (i/samples);
        if pt(1)>=box(1) && pt(1)<=box(1)+box(3) && pt(2)>=box(2) && pt(2)<=box(2)+box(4)
            hit = true; return;
        end
    end
end

function hit = rect_collision(corners, obs)
    hit = false;
    for k=1:4
        pt = corners(:,k);
        if pt(1)>=obs(1) && pt(1)<=obs(1)+obs(3) && pt(2)>=obs(2) && pt(2)<=obs(2)+obs(4)
            hit = true; return;
        end
    end
end

function nodes = get_kinematics(sys, q)
    pos = [q(1); q(2)];
    R = [cos(q(3)), -sin(q(3)); sin(q(3)), cos(q(3))];
    pj1 = pos + R * [sys.base_h_dist; 0]; % 关节1在基座上的安装位置
    
    ang1 = q(3) + q(4); % 绝对角度
    pj2 = pj1 + [sys.l1*cos(ang1); sys.l1*sin(ang1)];
    
    ang2 = ang1 + q(5); % 绝对角度
    pee = pj2 + [sys.l2*cos(ang2); sys.l2*sin(ang2)];
    
    nodes = [pos, pj1, pj2, pee];
end

function corners = get_corners(center, ang, w, h)
    R = [cos(ang), -sin(ang); sin(ang), cos(ang)];
    local = [-w/2, w/2, w/2, -w/2; -h/2, -h/2, h/2, h/2];
    corners = center + R * local;
end

% ---------------------------------------------------------
% Helper Functions
% ---------------------------------------------------------

function [idx, q_near] = nearest_neighbor(tree, q_samp)
    % 矢量化加速
    n = size(tree.q, 1);
    diff = tree.q - repmat(q_samp, n, 1);
    diff(:, 3:5) = angdiff_vec_batch(diff(:, 3:5)); % 批量处理角度差
    % 权重：基座位置权重高，角度权重低
    w = [1, 1, 0.5, 0.5, 0.5]; 
    dists = sum((diff .* repmat(w, n, 1)).^2, 2);
    [~, idx] = min(dists);
    q_near = tree.q(idx, :);
end

function d = dist_weighted(q1, q2)
    diff = q1 - q2;
    diff(3:5) = angdiff_vec(q1(3:5), q2(3:5));
    w = [1, 1, 0.5, 0.5, 0.5];
    d = norm(diff .* w);
end

function out = angdiff_vec(a, b)
    out = mod(b - a + pi, 2*pi) - pi;
end

function out = angdiff_vec_batch(delta)
    out = mod(delta + pi, 2*pi) - pi;
end

function path = build_path(T_Start, T_Goal, idx_s, idx_g)
    path1 = []; curr = idx_s;
    while curr ~= 0
        path1 = [T_Start.q(curr, :); path1];
        curr = T_Start.parent(curr);
    end
    path2 = []; curr = idx_g;
    while curr ~= 0
        path2 = [path2; T_Goal.q(curr, :)];
        curr = T_Goal.parent(curr);
    end
    path = [path1; path2];
end

% ---------------------------------------------------------
% Visualization
% ---------------------------------------------------------

function plot_robot(sys, q, color, alpha)
    nodes = get_kinematics(sys, q);
    corners = get_corners(nodes(:,1), q(3), sys.dim_base, sys.dim_base);
    patch(corners(1,:), corners(2,:), color, 'FaceAlpha', alpha, 'EdgeColor', 'none');
    plot(nodes(1,2:4), nodes(2,2:4), [color '-o'], 'LineWidth', 2);
end

function draw_obstacle(obs)
    rectangle('Position', obs, 'FaceColor', [0.8 0.2 0.2], 'EdgeColor', 'k');
end

function visualize_trajectory(sys, path, obs, lims)
    figure(2); clf; hold on; axis equal; grid on;
    xlim(lims(1,:)); ylim(lims(2,:));
    draw_obstacle(obs);
    title('Final Trajectory Animation');
    
    % 1. 绘制基座轨迹 (蓝色虚线)
    plot(path(:,1), path(:,2), 'b--', 'LineWidth', 1, 'DisplayName', 'Base Trajectory');
    
    % ---------------------------------------------------------
    % 2. [新增] 计算并绘制末端执行器轨迹
    % ---------------------------------------------------------
    ee_traj = zeros(size(path,1), 2); % 预分配内存
    for k = 1:size(path,1)
        nodes = get_kinematics(sys, path(k,:)); % 解算运动学
        ee_traj(k,:) = nodes(:,4)'; % 取第4个节点(末端)的坐标
    end
    % 绘制末端轨迹 (品红色实线)
    plot(ee_traj(:,1), ee_traj(:,2), 'm-', 'LineWidth', 1.5, 'DisplayName', 'EE Trajectory');
    legend show; % 显示图例区分
    % ---------------------------------------------------------

    h_base = patch('XData',[],'YData',[],'FaceColor',[0.6 0.6 1],'FaceAlpha',0.9);
    h_arm = plot([],[], 'k-o', 'LineWidth', 2, 'MarkerFaceColor','k');
    h_link0 = plot([],[], 'Color', [0.5 0.5 0.5], 'LineWidth', 3);
    
    % 播放动画 (总共约 100 帧)
    len = size(path,1);
    step = max(1, floor(len/100)); 
    
    for i = 1:step:len
        nodes = get_kinematics(sys, path(i,:));
        corners = get_corners(nodes(:,1), path(i,3), sys.dim_base, sys.dim_base);
        
        set(h_base, 'XData', corners(1,:), 'YData', corners(2,:));
        set(h_link0, 'XData', [nodes(1,1) nodes(1,2)], 'YData', [nodes(2,1) nodes(2,2)]);
        set(h_arm, 'XData', nodes(1,2:4), 'YData', nodes(2,2:4));
        drawnow;
        pause(0.02);
    end
    
    plot_robot(sys, path(end,:), 'g', 0.5);
end

