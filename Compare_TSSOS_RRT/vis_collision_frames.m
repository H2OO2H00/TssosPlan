function vis_collision_frames(d, sys, cfg, method_name)
%VIS_COLLISION_FRAMES  可视化碰撞时刻的机械臂完整姿态
%   vis_collision_frames(d, sys, cfg, 'RRT')

    if nargin < 4, method_name = 'Unknown'; end
    
    % 找到所有碰撞时刻
    [collision_frames, collision_details] = find_all_collisions(d, sys, cfg);
    
    if isempty(collision_frames)
        fprintf('%s: No collisions detected!\n', method_name);
        return;
    end
    
    fprintf('%s: Found %d collision frames\n', method_name, length(collision_frames));
    
    % 创建图形窗口
    fig = figure('Name', sprintf('%s - Collision Frames', method_name), ...
        'Color', 'w', 'Position', [50 50 1400 900]);
    
    n_frames = min(length(collision_frames), 6);  % 最多显示6个
    n_cols = 3;
    n_rows = ceil(n_frames / n_cols);
    
    for idx = 1:n_frames
        frame_idx = collision_frames(idx);
        detail = collision_details(idx);
        
        ax = subplot(n_rows, n_cols, idx);
        hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
        view(ax, 45, 28);
        title(ax, sprintf('Frame %d (t=%.2f)', frame_idx, frame_idx/size(d.pos,1)), 'FontSize', 10);
        
        % 绘制障碍物
        draw_obstacles_detailed(ax, sys.obs);
        
        % 绘制机械臂
        x = [d.pos(frame_idx,:), rot2rpy(get_rotation_at(d.R, frame_idx)), d.q(frame_idx,:)];
        draw_robot_arm(ax, x, sys, detail);
        
        % 设置坐标范围
        center = d.pos(frame_idx, :);
        axis(ax, [center(1)-2, center(1)+2, center(2)-2, center(2)+2, center(3)-2, center(3)+2]);
        xlabel(ax, 'X'); ylabel(ax, 'Y'); zlabel(ax, 'Z');
    end
    
    sgtitle(fig, sprintf('%s - Collision Frames (showing robot arm + links)', method_name), ...
        'FontSize', 14, 'FontWeight', 'bold');
end

function [collision_frames, collision_details] = find_all_collisions(d, sys, cfg)
    collision_frames = [];
    collision_details = struct('point', {}, 'obs_center', {}, 'obs_radius', {}, 'margin', {});
    
    obs = sys.obs;
    d_safe = 0.05;
    
    for i = 1:size(d.pos, 1)
        x = [d.pos(i,:), rot2rpy(get_rotation_at(d.R, i)), d.q(i,:)];
        pts = fk_check_points_local(x, sys);
        
        for j = 1:size(obs, 1)
            c = obs(j, 1:3); r = obs(j, 4) + d_safe;
            for k = 1:size(pts, 1)
                margin = norm(pts(k,:) - c) - r;
                if margin < 0
                    collision_frames(end+1) = i;
                    detail.point = pts(k,:);
                    detail.obs_center = c;
                    detail.obs_radius = r;
                    detail.margin = margin;
                    collision_details(end+1) = detail;
                    break;  % 只记录每个时刻的第一个碰撞
                end
            end
        end
    end
end

function draw_robot_arm(ax, x, sys, collision_detail)
    pos = x(1:3); Rb = rpy2rot_matlab(x(4:6)); angles = x(7:9);
    lens = sys.link_lengths; off = sys.j1_offset(:);
    
    % 基座
    T_base = eye(4); T_base(1:3,1:3) = Rb; T_base(1:3,4) = pos(:);
    
    % 关节位置 (使用与 plan.jl 一致的纯Z轴旋转)
    T_j1 = T_base * [eye(3), off; 0 0 0 1];
    T_j2 = T_j1 * rotz_se3(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
    T_j3 = T_j2 * rotz_se3(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
    T_ee = T_j3 * rotz_se3(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];
    
    % 提取位置
    p_base = pos;
    p_j1 = T_j1(1:3, 4)';
    p_j2 = T_j2(1:3, 4)';
    p_j3 = T_j3(1:3, 4)';
    p_ee = T_ee(1:3, 4)';
    
    points = [p_base; p_j1; p_j2; p_j3; p_ee];
    
    % 绘制连杆（粗线）
    for i = 1:size(points,1)-1
        is_collision_link = false;
        if ~isempty(collision_detail)
            % 检查这个连杆是否包含碰撞点
            mid = (points(i,:) + points(i+1,:)) / 2;
            if norm(mid - collision_detail.obs_center) < collision_detail.obs_radius + 0.1
                is_collision_link = true;
            end
        end
        
        if is_collision_link
            plot3(ax, [points(i,1), points(i+1,1)], ...
                  [points(i,2), points(i+1,2)], ...
                  [points(i,3), points(i+1,3)], ...
                  'r-', 'LineWidth', 6, 'DisplayName', 'Collision Link');
        else
            plot3(ax, [points(i,1), points(i+1,1)], ...
                  [points(i,2), points(i+1,2)], ...
                  [points(i,3), points(i+1,3)], ...
                  'b-', 'LineWidth', 4, 'DisplayName', 'Link');
        end
    end
    
    % 绘制关节（球体）
    joint_colors = {'g', 'c', 'm', 'y', 'k'};
    joint_names = {'Base', 'J1', 'J2', 'J3', 'EE'};
    for i = 1:size(points, 1)
        is_collision = false;
        if ~isempty(collision_detail)
            if norm(points(i,:) - collision_detail.obs_center) < collision_detail.obs_radius
                is_collision = true;
            end
        end
        
        if is_collision
            plot3(ax, points(i,1), points(i,2), points(i,3), ...
                  'ro', 'MarkerSize', 12, 'MarkerFaceColor', 'r', ...
                  'DisplayName', sprintf('%s (HIT)', joint_names{i}));
        else
            plot3(ax, points(i,1), points(i,2), points(i,3), ...
                  [joint_colors{i} 'o'], 'MarkerSize', 8, 'MarkerFaceColor', joint_colors{i}, ...
                  'DisplayName', joint_names{i});
        end
    end
    
    % 标记碰撞点
    if ~isempty(collision_detail)
        plot3(ax, collision_detail.point(1), collision_detail.point(2), collision_detail.point(3), ...
              'r*', 'MarkerSize', 20, 'LineWidth', 2, 'DisplayName', 'Collision Point');
    end
    
    % 绘制起点和终点
    plot3(ax, p_base(1), p_base(2), p_base(3), 's', ...
          'MarkerSize', 10, 'MarkerFaceColor', [0.2 0.8 0.3], 'MarkerEdgeColor', 'k');
end

function draw_obstacles_detailed(ax, obs)
    if isempty(obs), return; end
    [xs, ys, zs] = sphere(16);
    for i = 1:size(obs, 1)
        c = obs(i, 1:3); r = obs(i, 4);
        surf(ax, xs*r+c(1), ys*r+c(2), zs*r+c(3), ...
            'FaceColor', [0.9 0.2 0.2], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if isempty(findobj(ax, 'Type', 'Light'))
        light(ax, 'Position', [1 1 1], 'Style', 'infinite');
        lighting(ax, 'gouraud');
    end
end

function T = rotz_se3(th)
    c = cos(th); s = sin(th);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end

function R = rpy2rot_matlab(rpy)
    Rx = [1 0 0; 0 cos(rpy(1)) -sin(rpy(1)); 0 sin(rpy(1)) cos(rpy(1))];
    Ry = [cos(rpy(2)) 0 sin(rpy(2)); 0 1 0; -sin(rpy(2)) 0 cos(rpy(2))];
    Rz = [cos(rpy(3)) -sin(rpy(3)) 0; sin(rpy(3)) cos(rpy(3)) 0; 0 0 1];
    R = Rz * Ry * Rx;
end

function rpy = rot2rpy(R)
    sy = -R(3,1); cy = sqrt(max(0, 1-sy^2));
    if cy > 1e-8
        rpy = [atan2(R(3,2),R(3,3)), atan2(sy,cy), atan2(R(2,1),R(1,1))];
    else
        rpy = [atan2(-R(2,3),R(2,2)), atan2(sy,cy), 0];
    end
end

function R = get_rotation_at(Rstack, idx)
    sz = size(Rstack);
    if numel(sz) == 2, R = Rstack;
    elseif sz(1) == 3, R = Rstack(:, :, idx);
    else, R = reshape(Rstack(idx, :, :), 3, 3);
    end
end

function pts = fk_check_points_local(x, sys)
    pos = x(1:3); Rb = rpy2rot_matlab(x(4:6)); angles = x(7:9);
    lens = sys.link_lengths; off = sys.j1_offset(:);
    
    T_base = eye(4); T_base(1:3,1:3) = Rb; T_base(1:3,4) = pos(:);
    T_j1 = T_base * [eye(3), off; 0 0 0 1];
    T_j2 = T_j1 * rotz_se3(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
    T_j3 = T_j2 * rotz_se3(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
    T_ee = T_j3 * rotz_se3(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];
    
    pts = [pos(:)'; T_j1(1:3,4)'; T_j2(1:3,4)'; T_j3(1:3,4)'; T_ee(1:3,4)'];
end

% rotz_se3 函数已在 compare_vis.m 中定义，此处不需要重复定义
