function visualize_plan(filename, save_video, video_name)
% visualize_plan
%   plan.jl (batch_test_fixed) 求解结果可视化
%
% 用法:
%   visualize_plan();
%   visualize_plan('log_fixed_base_3_12.mat');
%   visualize_plan('log_fixed_base_3_12.mat', true, 'plan_anim.mp4');
%
% 说明:
%   - 自动读取 plan.jl 输出字段: p_base, q_joints, R_base, obstacles, S
%   - 绘制 base + 3R 机械臂动画
%   - 绘制基座轨迹、末端轨迹、障碍物、终点目标
%   - 额外绘制关节角曲线

    if nargin < 1 || isempty(filename), filename = 'log_fixed_base_3_12.mat'; end
    if nargin < 2 || isempty(save_video), save_video = false; end
    if nargin < 3 || isempty(video_name), video_name = 'visualize_plan.mp4'; end

    if ~isfile(filename)
        error('未找到文件: %s。请先在 Julia 中运行 plan.jl 生成 .mat 结果。', filename);
    end

    raw = load(filename);
    data = unwrap_result_struct(raw);

    required = {'p_base', 'q_joints', 'R_base'};
    for i = 1:numel(required)
        if ~isfield(data, required{i})
            top_keys = strjoin(fieldnames(raw), ', ');
            curr_keys = strjoin(fieldnames(data), ', ');
            error(['结果文件缺少字段: %s\n' ...
                   '顶层字段: %s\n' ...
                   '当前解析字段: %s\n' ...
                   '请确认 plan.jl 是否将结果写入了 p_base/q_joints/R_base。'], ...
                   required{i}, top_keys, curr_keys);
        end
    end

    if isfield(data, 'S')
        S = double(data.S);
    else
        S = 0.1;
    end
    SCALE = 1.0 / S;

    p_base = double(data.p_base);     % plan.jl 中已除以 S，单位 m
    q      = double(data.q_joints);
    Tn     = size(p_base, 1);
    dof    = size(q, 2);
    R_traj = normalize_R(data.R_base, Tn);

    obs_list = parse_obstacles(data, SCALE);

    has_start = isfield(data, 'X_base_start');
    has_goal  = isfield(data, 'X_end_target');
    if has_start
        X_start = double(data.X_base_start);
        X_start(1:3, 4) = X_start(1:3, 4) * SCALE;
    end
    if has_goal
        X_goal = double(data.X_end_target);
        X_goal(1:3, 4) = X_goal(1:3, 4) * SCALE;
    end

    theta_target = [];
    if isfield(data, 'theta_target')
        theta_target = double(data.theta_target(:))';
    end

    sys.link_lens = [0.5, 0.5, 0.5];
    sys.j1_offset = [0.5, 0.0, 0.0];
    sys.base_dim  = [0.50, 0.40, 0.30];
    sys.base_r    = 0.35;

    fig = figure('Name', 'plan.jl Trajectory Visualization', ...
        'Color', 'w', 'Position', [80 80 1280 820]);
    ax = axes('Parent', fig);
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
    view(ax, 135, 25);
    xlabel(ax, 'X (m)'); ylabel(ax, 'Y (m)'); zlabel(ax, 'Z (m)');
    light('Parent', ax, 'Position', [5 5 10], 'Style', 'local');
    light('Parent', ax, 'Position', [-5 -5 5], 'Style', 'local');
    lighting(ax, 'gouraud'); material(ax, 'dull');

    pts_all = p_base;
    if has_start, pts_all = [pts_all; X_start(1:3,4)']; end
    if has_goal,  pts_all = [pts_all; X_goal(1:3,4)'];  end
    for i = 1:numel(obs_list)
        pts_all = [pts_all; obs_list(i).center(:)']; %#ok<AGROW>
    end
    margin = 0.6;
    xlim(ax, [min(pts_all(:,1))-margin, max(pts_all(:,1))+margin]);
    ylim(ax, [min(pts_all(:,2))-margin, max(pts_all(:,2))+margin]);
    zlim(ax, [min(pts_all(:,3))-margin, max(pts_all(:,3))+margin]);

    for i = 1:numel(obs_list)
        draw_sphere(obs_list(i).center, obs_list(i).radius, [0.85 0.25 0.25], 0.30);
        text(obs_list(i).center(1), obs_list(i).center(2), obs_list(i).center(3) + obs_list(i).radius + 0.12, ...
            sprintf('Obs%d', i), 'Color', [0.6 0 0], 'FontSize', 10, ...
            'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    end

    if has_start
        draw_pose_marker(X_start, sys.base_dim, [0.2 0.8 0.3], 0.18, 0.25, 'Base Start');
    end

    X_base_end = eye(4);
    X_base_end(1:3,1:3) = squeeze(R_traj(Tn,:,:));
    X_base_end(1:3,4) = p_base(Tn,:)';
    draw_pose_marker(X_base_end, sys.base_dim, [0.95 0.85 0.1], 0.18, 0.25, 'Base End');

    if has_goal
        p_goal = X_goal(1:3,4)';
        plot3(ax, p_goal(1), p_goal(2), p_goal(3), 'p', 'MarkerSize', 18, ...
            'MarkerFaceColor', [1 0.5 0], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
        text(p_goal(1), p_goal(2), p_goal(3)+0.12, 'EE Goal', ...
            'Color', [0.85 0.4 0], 'FontSize', 10, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center');
    end

    plot3(ax, p_base(:,1), p_base(:,2), p_base(:,3), '-', 'Color', [0 0.6 0.9], 'LineWidth', 1.8);
    plot3(ax, p_base(:,1), p_base(:,2), p_base(:,3), 'o', ...
        'MarkerSize', 4, 'MarkerFaceColor', [0 0.6 0.9], 'MarkerEdgeColor', 'none');

    h_base = patch('Parent', ax, 'Vertices', [], ...
        'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8], ...
        'FaceColor', [0.25 0.45 0.85], 'FaceAlpha', 0.85, ...
        'EdgeColor', 'k', 'LineWidth', 0.5);
    h_links = plot3(ax, NaN, NaN, NaN, '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 4.5);
    h_joints = plot3(ax, NaN, NaN, NaN, 'o', 'MarkerSize', 7, ...
        'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
    h_ee_trail = plot3(ax, NaN, NaN, NaN, '-', 'Color', [0.95 0.2 0.6], 'LineWidth', 1.8);

    h_frames = gobjects(1, 5);
    for i = 1:5
        h_frames(i) = hgtransform('Parent', ax);
        plot3(h_frames(i), [0 0.18], [0 0],    [0 0],    'r', 'LineWidth', 2);
        plot3(h_frames(i), [0 0],    [0 0.18], [0 0],    'g', 'LineWidth', 2);
        plot3(h_frames(i), [0 0],    [0 0],    [0 0.18], 'b', 'LineWidth', 2);
    end
    h_title = title(ax, '');

    vw = [];
    if save_video
        vw = VideoWriter(video_name, 'MPEG-4');
        vw.FrameRate = 20;
        vw.Quality = 95;
        open(vw);
    end

    ee_hist = zeros(0, 3);
    for t = 1:Tn
        Rb = squeeze(R_traj(t,:,:));
        [U, ~, V] = svd(Rb);
        Rb = U * diag([1, 1, det(U*V')]) * V';

        frames = get_robot_frames(p_base(t,:), Rb, q(t,:), sys);
        pts = cat(1, frames.t);
        ee_pos = frames(end).t;
        ee_hist = [ee_hist; ee_pos]; %#ok<AGROW>

        set(h_base, 'Vertices', get_box_vertices(p_base(t,:), Rb, sys.base_dim));
        set(h_links, 'XData', pts(:,1), 'YData', pts(:,2), 'ZData', pts(:,3));
        set(h_joints, 'XData', pts(:,1), 'YData', pts(:,2), 'ZData', pts(:,3));
        set(h_ee_trail, 'XData', ee_hist(:,1), 'YData', ee_hist(:,2), 'ZData', ee_hist(:,3));
        for i = 1:5
            set(h_frames(i), 'Matrix', frames(i).T);
        end

        if has_goal
            err = norm(ee_pos - X_goal(1:3,4)');
            set(h_title, 'String', sprintf('Step %d/%d  |  EE = [%.3f, %.3f, %.3f]  |  ||EE-Goal|| = %.4f m', ...
                t, Tn, ee_pos(1), ee_pos(2), ee_pos(3), err));
        else
            set(h_title, 'String', sprintf('Step %d/%d', t, Tn));
        end

        drawnow;
        if ~isempty(vw), writeVideo(vw, getframe(fig)); end
        pause(0.05);
    end

    if ~isempty(vw), close(vw); end

    fig2 = figure('Name', 'Joint Angles vs Time', 'Color', 'w', 'Position', [120 100 900 700]);
    for k = 1:dof
        subplot(dof,1,k);
        plot(1:Tn, q(:,k), '-o', 'Color', [0 0.45 0.74], ...
            'LineWidth', 1.6, 'MarkerFaceColor', [0 0.45 0.74], 'MarkerSize', 4);
        hold on; grid on; box on;
        if ~isempty(theta_target) && k <= numel(theta_target)
            yline(theta_target(k), '--', sprintf('target = %.3f', theta_target(k)), ...
                'Color', [0.85 0.33 0.1], 'LineWidth', 1.4);
        end
        ylabel(sprintf('q_%d (rad)', k));
        if k == 1, title('Joint Angles Trajectory (plan.jl)'); end
        if k == dof, xlabel('Time Step'); end
        xlim([1, Tn]);
    end

    fprintf('\n================ visualize_plan Summary ================\n');
    fprintf('file: %s\n', filename);
    fprintf('steps: %d, dof: %d, S: %.3f\n', Tn, dof, S);
    fprintf('base start: [%.4f %.4f %.4f]\n', p_base(1,:));
    fprintf('base end  : [%.4f %.4f %.4f]\n', p_base(end,:));
    if has_goal
        fprintf('final EE  : [%.4f %.4f %.4f]\n', ee_hist(end,:));
        fprintf('goal EE   : [%.4f %.4f %.4f]\n', X_goal(1:3,4)');
        fprintf('EE error  : %.6e m\n', norm(ee_hist(end,:) - X_goal(1:3,4)'));
    end
    fprintf('========================================================\n');
end

function out = unwrap_result_struct(in)
%UNWRAP_RESULT_STRUCT 兼容 Julia MAT 写出的嵌套结构
% 典型情况:
%   data.log_data.p_base
%   data.result.p_base
%   data.some_field.some_other_field.p_base
    out = in;
    required = {'p_base', 'q_joints', 'R_base'};

    if has_required_fields(out, required)
        return;
    end

    % 先尝试多层“单字段解包”
    for depth = 1:4
        f = fieldnames(out);
        if numel(f) == 1 && isstruct(out.(f{1}))
            out = out.(f{1});
            if has_required_fields(out, required)
                return;
            end
        else
            break;
        end
    end

    % 再在当前层中查找“包含 required 的子结构”
    f = fieldnames(out);
    for i = 1:numel(f)
        v = out.(f{i});
        if isstruct(v) && has_required_fields(v, required)
            out = v;
            return;
        end
    end
end

function tf = has_required_fields(s, required)
    tf = true;
    for i = 1:numel(required)
        if ~isfield(s, required{i})
            tf = false;
            return;
        end
    end
end

function R_out = normalize_R(R_in, Tn)
    sz = size(R_in);
    if numel(sz) == 3 && sz(1) == Tn && sz(2) == 3 && sz(3) == 3
        R_out = double(R_in);
    elseif numel(sz) == 3 && sz(1) == 3 && sz(2) == 3 && sz(3) == Tn
        R_out = permute(double(R_in), [3,1,2]);
    else
        warning('R_base 维度异常: %s，改用单位阵。', mat2str(sz));
        R_out = repmat(reshape(eye(3), 1, 3, 3), Tn, 1, 1);
    end
end

function obs_list = parse_obstacles(data, SCALE)
    obs_list = struct('center', {}, 'radius', {});
    if ~isfield(data, 'obstacles'), return; end
    raw = data.obstacles;
    if isstruct(raw)
        for i = 1:numel(raw)
            obs_list(i).center = double(raw(i).center(:))' * SCALE;
            obs_list(i).radius = double(raw(i).radius) * SCALE;
        end
    elseif iscell(raw)
        for i = 1:numel(raw)
            obs_list(i).center = double(raw{i}.center(:))' * SCALE;
            obs_list(i).radius = double(raw{i}.radius) * SCALE;
        end
    end
end

function frames = get_robot_frames(base_pos, base_R, q, sys)
    rotz  = @(th) [cos(th) -sin(th) 0 0; sin(th) cos(th) 0 0; 0 0 1 0; 0 0 0 1];
    trans = @(p)  [eye(3) p(:); 0 0 0 1];

    T_base = eye(4);
    T_base(1:3,1:3) = base_R;
    T_base(1:3,4)   = base_pos(:);

    T_j1root = T_base * trans(sys.j1_offset);
    T_j1 = T_j1root * rotz(q(1)) * trans([sys.link_lens(1); 0; 0]);
    T_j2 = T_j1     * rotz(q(2)) * trans([sys.link_lens(2); 0; 0]);
    T_ee = T_j2     * rotz(q(3)) * trans([sys.link_lens(3); 0; 0]);

    frames(1).T = T_base;   frames(1).t = T_base(1:3,4)';
    frames(2).T = T_j1root; frames(2).t = T_j1root(1:3,4)';
    frames(3).T = T_j1;     frames(3).t = T_j1(1:3,4)';
    frames(4).T = T_j2;     frames(4).t = T_j2(1:3,4)';
    frames(5).T = T_ee;     frames(5).t = T_ee(1:3,4)';
end

function verts = get_box_vertices(center, R, dims)
    dx = dims(1)/2; dy = dims(2)/2; dz = dims(3)/2;
    local = [-dx -dy -dz;  dx -dy -dz;  dx  dy -dz; -dx  dy -dz; ...
             -dx -dy  dz;  dx -dy  dz;  dx  dy  dz; -dx  dy  dz]';
    verts = (center(:) + R*local)';
end

function h = draw_sphere(c, r, col, alpha)
    [xs, ys, zs] = sphere(28);
    h = surf(xs*r + c(1), ys*r + c(2), zs*r + c(3), ...
        'FaceColor', col, 'FaceAlpha', alpha, ...
        'EdgeColor', 'none', 'FaceLighting', 'gouraud');
end

function draw_pose_marker(T, dim, col, box_alpha, axis_len, label)
    R = T(1:3,1:3); p = T(1:3,4)';
    V = get_box_vertices(p, R, dim);
    F = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    patch('Vertices', V, 'Faces', F, ...
        'FaceColor', col, 'FaceAlpha', box_alpha, ...
        'EdgeColor', col*0.5, 'LineWidth', 0.8);

    o = p;
    ex = p + (R * [axis_len;0;0])';
    ey = p + (R * [0;axis_len;0])';
    ez = p + (R * [0;0;axis_len])';
    plot3([o(1) ex(1)], [o(2) ex(2)], [o(3) ex(3)], 'r-', 'LineWidth', 2);
    plot3([o(1) ey(1)], [o(2) ey(2)], [o(3) ey(3)], 'g-', 'LineWidth', 2);
    plot3([o(1) ez(1)], [o(2) ez(2)], [o(3) ez(3)], 'b-', 'LineWidth', 2);

    if nargin >= 6 && ~isempty(label)
        text(p(1), p(2), p(3) + dim(3)/2 + 0.12, label, ...
            'Color', col*0.6, 'FontSize', 11, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center');
    end
end
