function compare_vis()
%COMPARE_VIS  RRT / TrajOpt / TSSOS 三路对比可视化
%
% 需先运行: run_rrt, run_trajopt, julia run_plan.jl

    clc;
    this_dir = fileparts(mfilename('fullpath'));
    addpath(this_dir);
    addpath(fullfile(this_dir, '..', 'RRT_TSSOS'));

    cfg = config_shared();
    num_eval = 100;

    f_rrt    = fullfile(cfg.result_dir, 'rrt_result.mat');
    f_traj   = fullfile(cfg.result_dir, 'trajopt_result.mat');
    f_tssos  = fullfile(cfg.result_dir, 'tssos_result.mat');

    if ~isfile(f_rrt),   error('缺少 %s，请先 run_rrt', f_rrt); end
    if ~isfile(f_tssos), error('缺少 %s，请先 julia run_plan.jl', f_tssos); end

    has_traj = isfile(f_traj);
    if ~has_traj
        warning('缺少 %s，跳过 TrajOpt（请先 run_trajopt）', f_traj);
    end

    fprintf('Loading comparison data...\n');
    [d_rrt, d_tssos, sys, meta_rrt, meta_tssos] = load_compare_data(f_rrt, f_tssos, cfg);

    d_traj = []; meta_traj = struct();
    if has_traj
        [d_traj, meta_traj] = load_trajopt_data(f_traj);
    end

    d_rrt_res    = resample_trajectory(d_rrt, num_eval);
    d_tssos_res  = resample_trajectory(d_tssos, num_eval);
    if ~isempty(d_traj)
        d_traj_res = resample_trajectory(d_traj, num_eval);
    else
        d_traj_res = [];
    end

    fprintf('Computing forward kinematics...\n');
    ee_rrt   = calc_fk_batch(d_rrt_res, sys);
    ee_tssos = calc_fk_batch(d_tssos_res, sys);
    if ~isempty(d_traj_res)
        ee_traj = calc_fk_batch(d_traj_res, sys);
    else
        ee_traj = [];
    end

    d_safe_check = 0.0;
    m_rrt   = calc_metrics(d_rrt_res, ee_rrt);
    m_tssos = calc_metrics(d_tssos_res, ee_tssos);
    c_rrt   = check_path_collision(d_rrt_res, sys, d_safe_check);
    c_tssos = check_path_collision(d_tssos_res, sys, d_safe_check);
    if ~isempty(d_traj_res)
        m_traj = calc_metrics(d_traj_res, ee_traj);
        c_traj = check_path_collision(d_traj_res, sys, d_safe_check);
    else
        m_traj = struct('len_base', NaN, 'len_ee', NaN, 'smooth_q', NaN);
        c_traj = struct('min_margin', NaN, 'violations', NaN);
    end

    print_summary(meta_rrt, meta_traj, meta_tssos, m_rrt, m_traj, m_tssos, c_rrt, c_traj, c_tssos);

    s_rrt   = {'Color', [0.2 0.75 0.3], 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'RRT'};
    s_traj  = {'Color', [0.85 0.1 0.55], 'LineStyle', '-',  'LineWidth', 1.8, 'DisplayName', 'TrajOpt'};
    s_tssos = {'Color', [0.1 0.35 0.9], 'LineStyle', '-',  'LineWidth', 2.2, ...
               'Marker', 'o', 'MarkerSize', 4, 'DisplayName', 'TSSOS'};

    fig1 = figure('Name', '3-Way Spatial', 'Color', 'w', 'Position', [40 60 1400 620]);

    ax1 = subplot(1, 2, 1); hold(ax1, 'on'); grid(ax1, 'on'); axis(ax1, 'equal'); view(ax1, 45, 28);
    title(ax1, 'Base Trajectory', 'FontSize', 14);
    draw_obstacles(ax1, sys.obs);
    plot3(ax1, d_rrt_res.pos(:,1), d_rrt_res.pos(:,2), d_rrt_res.pos(:,3), s_rrt{:});
    if ~isempty(d_traj_res)
        plot3(ax1, d_traj_res.pos(:,1), d_traj_res.pos(:,2), d_traj_res.pos(:,3), s_traj{:});
    end
    plot3(ax1, d_tssos_res.pos(:,1), d_tssos_res.pos(:,2), d_tssos_res.pos(:,3), s_tssos{:});
    plot3(ax1, cfg.q_start(1), cfg.q_start(2), cfg.q_start(3), 's', ...
        'MarkerSize', 10, 'MarkerFaceColor', [0.2 0.8 0.3], 'MarkerEdgeColor', 'k', 'DisplayName', 'Start');
    plot3(ax1, cfg.q_goal(1), cfg.q_goal(2), cfg.q_goal(3), 'p', ...
        'MarkerSize', 14, 'MarkerFaceColor', [1 0.4 0], 'MarkerEdgeColor', 'k', 'DisplayName', 'Goal');
    xlabel(ax1, 'X (m)'); ylabel(ax1, 'Y (m)'); zlabel(ax1, 'Z (m)');
    legend(ax1, 'Location', 'best');

    ax2 = subplot(1, 2, 2); hold(ax2, 'on'); grid(ax2, 'on'); axis(ax2, 'equal'); view(ax2, 45, 28);
    title(ax2, 'End-Effector Trajectory', 'FontSize', 14);
    draw_obstacles(ax2, sys.obs);
    plot3(ax2, ee_rrt(:,1), ee_rrt(:,2), ee_rrt(:,3), s_rrt{:});
    if ~isempty(ee_traj)
        plot3(ax2, ee_traj(:,1), ee_traj(:,2), ee_traj(:,3), s_traj{:});
    end
    plot3(ax2, ee_tssos(:,1), ee_tssos(:,2), ee_tssos(:,3), s_tssos{:});
    ee_goal = ee_tssos(end, :);
    plot3(ax2, ee_goal(1), ee_goal(2), ee_goal(3), 'p', ...
        'MarkerSize', 14, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'DisplayName', 'EE Target');
    xlabel(ax2, 'X (m)'); ylabel(ax2, 'Y (m)'); zlabel(ax2, 'Z (m)');
    legend(ax2, 'Location', 'best');
    sgtitle(fig1, 'RRT vs TrajOpt (SCP) vs TSSOS — Aligned Scene', 'FontSize', 15, 'FontWeight', 'bold');

    fig2 = figure('Name', 'Smoothness', 'Color', 'w', 'Position', [80 80 1100 420]);
    acc_rrt   = sum(diff(d_rrt_res.q, 2).^2, 2);
    acc_tssos = sum(diff(d_tssos_res.q, 2).^2, 2);
    hold on; grid on; box on;
    title('Joint Acceleration Energy (lower = smoother)', 'FontSize', 14);
    plot(smooth(acc_rrt, 5), 'Color', [0.5 0.85 0.5], 'LineWidth', 1.2, 'DisplayName', 'RRT');
    if ~isempty(d_traj_res)
        acc_traj = sum(diff(d_traj_res.q, 2).^2, 2);
        plot(acc_traj, 'Color', [0.85 0.1 0.55], 'LineWidth', 1.8, 'DisplayName', 'TrajOpt');
    end
    plot(acc_tssos, 'Color', [0.1 0.35 0.9], 'LineWidth', 2.0, 'DisplayName', 'TSSOS');
    set(gca, 'YScale', 'log');
    xlabel('Resampled Time Step'); ylabel('Sum Squared Joint Accel');
    legend('Location', 'best');

    fig3 = figure('Name', 'Joint Angles', 'Color', 'w', 'Position', [100 100 1000 700]);
    t_rrt   = linspace(0, 1, size(d_rrt_res.q, 1));
    t_tssos = linspace(0, 1, size(d_tssos_res.q, 1));
    if ~isempty(d_traj_res)
        t_traj = linspace(0, 1, size(d_traj_res.q, 1));
    end
    for k = 1:3
        subplot(3, 1, k); hold on; grid on; box on;
        plot(t_rrt, d_rrt_res.q(:,k), '--', 'Color', [0.2 0.7 0.3], 'LineWidth', 1.3, 'DisplayName', 'RRT');
        if ~isempty(d_traj_res)
            plot(t_traj, d_traj_res.q(:,k), '-', 'Color', [0.85 0.1 0.55], 'LineWidth', 1.6, 'DisplayName', 'TrajOpt');
        end
        plot(t_tssos, d_tssos_res.q(:,k), '-o', 'Color', [0.1 0.35 0.9], 'LineWidth', 1.6, ...
            'MarkerSize', 3, 'MarkerFaceColor', [0.1 0.35 0.9], 'DisplayName', 'TSSOS');
        yline(cfg.theta_target(k), '--', 'Color', [0.85 0.33 0.1], 'LineWidth', 1.2);
        ylabel(sprintf('q_%d (rad)', k));
        if k == 1, title('Joint Angles (normalized time)'); end
        if k == 3, xlabel('Normalized Time'); end
        legend('Location', 'best');
    end

    fig4 = figure('Name', 'Metrics Bar', 'Color', 'w', 'Position', [120 120 1100 400]);
    names = {'RRT', 'TrajOpt', 'TSSOS'};
    if isempty(d_traj_res), names = {'RRT', 'TSSOS'}; end

    subplot(1, 3, 1);
    if ~isempty(d_traj_res)
        bar([m_rrt.len_base, m_traj.len_base, m_tssos.len_base], 0.6);
        set(gca, 'XTickLabel', names);
    else
        bar([m_rrt.len_base, m_tssos.len_base], 0.6);
        set(gca, 'XTickLabel', {'RRT', 'TSSOS'});
    end
    ylabel('Path Length (m)'); title('Base Path Length'); grid on;

    subplot(1, 3, 2);
    if ~isempty(d_traj_res)
        bar([m_rrt.smooth_q, m_traj.smooth_q, m_tssos.smooth_q], 0.6);
        set(gca, 'XTickLabel', names);
    else
        bar([m_rrt.smooth_q, m_tssos.smooth_q], 0.6);
        set(gca, 'XTickLabel', {'RRT', 'TSSOS'});
    end
    ylabel('Mean Accel Energy'); title('Joint Smoothness'); grid on;
    set(gca, 'YScale', 'log');

    subplot(1, 3, 3);
    t_rrt_s = getfield_safe(meta_rrt, 'elapsed', NaN);
    t_traj_s = getfield_safe(meta_traj, 'elapsed', NaN);
    t_tssos_s = getfield_safe(meta_tssos, 'elapsed', NaN);
    if ~isempty(d_traj_res)
        bar([t_rrt_s, t_traj_s, t_tssos_s], 0.6);
        set(gca, 'XTickLabel', names);
    else
        bar([t_rrt_s, t_tssos_s], 0.6);
        set(gca, 'XTickLabel', {'RRT', 'TSSOS'});
    end
    ylabel('Time (s)'); title('Planning Time'); grid on;
    sgtitle(fig4, 'Quantitative Comparison (aligned ICs)', 'FontWeight', 'bold');

    fprintf('\nVisualization complete.\n');
    
    % 碰撞帧可视化（显示完整机械臂姿态）
    fprintf('\n--- Generating collision frame visualizations ---\n');
    
    % 为每个有碰撞的方法生成可视化
    if c_rrt.min_margin < 0
        fprintf('Generating RRT collision frames...\n');
        vis_collision_frames(d_rrt_res, sys, cfg, 'RRT');
    end
    if c_traj.min_margin < 0
        fprintf('Generating TrajOpt collision frames...\n');
        vis_collision_frames(d_traj_res, sys, cfg, 'TrajOpt');
    end
    if c_tssos.min_margin < 0
        fprintf('Generating TSSOS collision frames...\n');
        vis_collision_frames(d_tssos_res, sys, cfg, 'TSSOS');
    end
end

%% ===================== 数据加载 =====================
function [d_traj, meta] = load_trajopt_data(f_traj)
    raw = load(f_traj);
    if isfield(raw, 'meta'), meta = raw.meta; else, meta = struct(); end
    if isfield(raw, 'traj_path')
        p = raw.traj_path;
    else
        error('trajopt_result.mat 缺少 traj_path');
    end
    d_traj.pos = p(:, 1:3);
    d_traj.q   = p(:, 7:9);
    N = size(p, 1);
    d_traj.R = zeros(3, 3, N);
    for i = 1:N
        d_traj.R(:, :, i) = rpy2rot_matlab(p(i, 4:6));
    end
end

function [d_r, d_o, sys, meta_r, meta_o] = load_compare_data(f_r, f_o, cfg)
    raw_r = load(f_r);
    raw_o = load(f_o);
    if isfield(raw_r, 'meta'), meta_r = raw_r.meta; else, meta_r = struct(); end
    meta_o = unwrap_tssos_meta(raw_o);
    if isfield(raw_r, 'rrt_path') && ~isempty(raw_r.rrt_path)
        p = raw_r.rrt_path;
    else
        p = zeros(0, 9);
    end
    d_r.pos = p(:, 1:3);
    d_r.q   = p(:, 7:9);
    N = size(p, 1);
    d_r.R = zeros(3, 3, max(N, 1));
    for i = 1:N
        d_r.R(:, :, i) = rpy2rot_matlab(p(i, 4:6));
    end
    raw_o = unwrap_tssos_struct(raw_o);
    d_o.pos = raw_o.p_base;
    d_o.q   = raw_o.q_joints;
    R_temp  = raw_o.R_base;
    sz = size(R_temp);
    if numel(sz) == 3 && sz(1) ~= 3
        d_o.R = permute(R_temp, [2, 3, 1]);
    else
        d_o.R = R_temp;
    end
    sys.obs = cfg.obstacles;
    sys.link_lengths = cfg.sys.link_lengths;
    sys.base_dim     = cfg.sys.dim_base;
    sys.j1_offset    = cfg.sys.j1_offset;
    sys.base_r       = cfg.sys.base_r;
end

function out = unwrap_tssos_struct(in)
    out = in;
    req = {'p_base', 'q_joints', 'R_base'};
    if has_fields(out, req), return; end
    f = fieldnames(out);
    for i = 1:numel(f)
        v = out.(f{i});
        if isstruct(v) && has_fields(v, req)
            out = v; return;
        end
    end
end

function meta = unwrap_tssos_meta(raw)
    s = unwrap_tssos_struct(raw);
    meta = struct();
    if isfield(s, 'success'), meta.success = logical(s.success); end
    if isfield(s, 'elapsed'), meta.elapsed = double(s.elapsed); end
    if isfield(s, 'collision_free'), meta.collision_free = logical(s.collision_free); end
    if isfield(s, 'Time'), meta.time_steps = double(s.Time); end
end

function tf = has_fields(s, req)
    tf = true;
    for i = 1:numel(req)
        if ~isfield(s, req{i}), tf = false; return; end
    end
end

function v = getfield_safe(s, name, default)
    if isstruct(s) && isfield(s, name), v = s.(name); else, v = default; end
end

%% ===================== 运动学 / 指标 =====================
function ee = calc_fk_batch(data, sys)
    N = size(data.pos, 1);
    ee = zeros(N, 3);
    l = sys.link_lengths;
    off = sys.j1_offset(:);
    for i = 1:N
        T = eye(4);
        T(1:3, 1:3) = get_rotation_at(data.R, i);
        T(1:3, 4)   = data.pos(i, :)';
        T = T * [eye(3), off; 0 0 0 1];
        q = data.q(i, :);
        % 使用与 plan.jl / SpaceRobotPlanner3D_aligned 一致的纯Z轴旋转
        T = T * rotz_se3(q(1)) * [eye(3), [l(1); 0; 0]; 0 0 0 1];
        T = T * rotz_se3(q(2)) * [eye(3), [l(2); 0; 0]; 0 0 0 1];
        T = T * rotz_se3(q(3)) * [eye(3), [l(3); 0; 0]; 0 0 0 1];
        ee(i, :) = T(1:3, 4)';
    end
end

function m = calc_metrics(d, ee)
    m.len_base = sum(sqrt(sum(diff(d.pos).^2, 2)));
    m.len_ee   = sum(sqrt(sum(diff(ee).^2, 2)));
    acc_q = diff(d.q, 2);
    if isempty(acc_q), m.smooth_q = NaN; else, m.smooth_q = mean(sum(acc_q.^2, 2)); end
end

function d_new = resample_trajectory(d, num)
    N = size(d.pos, 1);
    if N < 2 || N == num, d_new = d; return; end
    t_old = 1:N;
    t_new = linspace(1, N, num);
    d_new.pos = interp1(t_old, d.pos, t_new);
    d_new.q   = interp1(t_old, d.q,   t_new);
    rpy = zeros(N, 3);
    for i = 1:N, rpy(i,:) = rot2rpy(get_rotation_at(d.R, i)); end
    rpy_new = interp1(t_old, rpy, t_new);
    d_new.R = eul2rotm(rpy_new);
end

function coll = check_path_collision(d, sys, d_safe)
    %CHECK_PATH_COLLISION 只检查基座和末端执行器的碰撞
    if nargin < 3, d_safe = 0.05; end
    coll.min_margin = Inf;
    coll.violations = 0;
    coll.worst_point = [];
    coll.worst_obs = [];
    obs = sys.obs;
    
    for i = 1:size(d.pos, 1)
        % 基座位置
        base_pos = d.pos(i, :);
        
        % 末端执行器位置（通过正向运动学计算）
        x = [base_pos, rot2rpy(get_rotation_at(d.R, i)), d.q(i,:)];
        ee_pos = calc_ee_position(x, sys);
        
        % 只检查基座和末端两个点
        check_points = [base_pos; ee_pos];
        point_names = {'Base', 'EE'};
        
        for j = 1:size(obs, 1)
            c = obs(j, 1:3); r = obs(j, 4) + d_safe;
            for k = 1:size(check_points, 1)
                margin = norm(check_points(k,:) - c) - r;
                if margin < coll.min_margin
                    coll.min_margin = margin;
                    coll.worst_point = check_points(k,:);
                    coll.worst_obs = c;
                    coll.worst_point_name = point_names{k};
                end
                if margin < 0
                    coll.violations = coll.violations + 1;
                    fprintf('  Collision: %s at [%.3f, %.3f, %.3f] with obstacle [%.3f, %.3f, %.3f], margin=%.4f\n', ...
                        point_names{k}, check_points(k,1), check_points(k,2), check_points(k,3), ...
                        c(1), c(2), c(3), margin);
                end
            end
        end
    end
end

function ee_pos = calc_ee_position(x, sys)
    % 计算末端执行器位置 (使用与 plan.jl 一致的纯Z轴旋转)
    pos = x(1:3); Rb = rpy2rot_matlab(x(4:6)); angles = x(7:9);
    lens = sys.link_lengths; off = sys.j1_offset(:);
    
    T_base = eye(4); T_base(1:3,1:3) = Rb; T_base(1:3,4) = pos(:);
    T_j1 = T_base * [eye(3), off; 0 0 0 1];
    T_j2 = T_j1 * rotz_se3_cmp(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
    T_j3 = T_j2 * rotz_se3_cmp(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
    T_ee = T_j3 * rotz_se3_cmp(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];
    
    ee_pos = T_ee(1:3, 4)';
end

function T = rotz_se3_cmp(th)
    c = cos(th); s = sin(th);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end

function print_summary(meta_r, meta_t, meta_o, m_r, m_t, m_o, c_r, c_t, c_o)
    fprintf('\n================================================================================\n');
    fprintf('  RRT  vs  TrajOpt (SCP)  vs  TSSOS  —  Aligned Comparison\n');
    fprintf('  (Collision check: Base + End-Effector only, d_safe = 0.05m)\n');
    fprintf('================================================================================\n');
    fprintf('%-22s | %-12s | %-12s | %-12s\n', 'Item', 'RRT', 'TrajOpt', 'TSSOS');
    fprintf('----------------------|--------------|--------------|--------------\n');
    fprintf('%-22s | %-12s | %-12s | %-12s\n', 'Success', ...
        fld(meta_r,'success'), fld(meta_t,'success'), fld(meta_o,'success'));
    if isfield(meta_t, 'init_mode')
        fprintf('TrajOpt init_mode: %s\n', meta_t.init_mode);
    end
    fprintf('%-22s | %-12.2f | %-12.2f | %-12.2f\n', 'Planning Time (s)', ...
        getfield_safe(meta_r,'elapsed',NaN), getfield_safe(meta_t,'elapsed',NaN), getfield_safe(meta_o,'elapsed',NaN));
    fprintf('%-22s | %-12.4f | %-12.4f | %-12.4f\n', 'Base Path (m)', m_r.len_base, m_t.len_base, m_o.len_base);
    fprintf('%-22s | %-12.4f | %-12.4f | %-12.4f\n', 'EE Path (m)', m_r.len_ee, m_t.len_ee, m_o.len_ee);
    fprintf('%-22s | %-12.2e | %-12.2e | %-12.2e\n', 'Joint Smoothness', m_r.smooth_q, m_t.smooth_q, m_o.smooth_q);
    fprintf('%-22s | %-12.4f | %-12.4f | %-12.4f\n', 'Min Clearance (m)', c_r.min_margin, c_t.min_margin, c_o.min_margin);
    fprintf('%-22s | %-12d | %-12d | %-12d\n', 'Collision Violations', c_r.violations, c_t.violations, c_o.violations);
    fprintf('================================================================================\n');
    
    % 详细碰撞分析
    fprintf('\n--- Collision Analysis (Base + EE only) ---\n');
    methods = {'RRT', 'TrajOpt', 'TSSOS'};
    coll_data = {c_r, c_t, c_o};
    for i = 1:3
        c = coll_data{i};
        if c.min_margin < 0
            point_type = '';
            if isfield(c, 'worst_point_name')
                point_type = sprintf(' (%s)', c.worst_point_name);
            end
            fprintf('  %s: COLLISION DETECTED! margin=%.4f, violations=%d%s\n', ...
                methods{i}, c.min_margin, c.violations, point_type);
            if ~isempty(c.worst_point)
                fprintf('    Worst point: [%.3f, %.3f, %.3f] near obstacle: [%.3f, %.3f, %.3f]\n', ...
                    c.worst_point(1), c.worst_point(2), c.worst_point(3), ...
                    c.worst_obs(1), c.worst_obs(2), c.worst_obs(3));
            end
        else
            fprintf('  %s: Collision-free (margin=%.4f)\n', methods{i}, c.min_margin);
        end
    end
    
    if m_o.smooth_q < m_r.smooth_q && m_o.smooth_q < m_t.smooth_q
        fprintf('\n>> TSSOS 关节轨迹最平滑\n');
    end
    if m_o.len_base < m_r.len_base
        fprintf('>> TSSOS 基座路径最短\n');
    end
    fprintf('\n');
end

function s = fld(meta, name)
    if isstruct(meta) && isfield(meta, name), s = string(meta.(name)); else, s = 'N/A'; end
end

%% ===================== 绘图 / 几何 =====================
function draw_obstacles(ax, obs)
    if isempty(obs), return; end
    [xs, ys, zs] = sphere(28);
    axes(ax); hold(ax, 'on');
    for i = 1:size(obs, 1)
        c = obs(i, 1:3); r = obs(i, 4);
        surf(ax, xs*r+c(1), ys*r+c(2), zs*r+c(3), ...
            'FaceColor', [0.8 0.15 0.15], 'FaceAlpha', 0.28, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    if isempty(findobj(ax, 'Type', 'Light'))
        light(ax, 'Position', [1 1 1], 'Style', 'infinite');
        lighting(ax, 'gouraud');
    end
end

function pts = fk_check_points_local(x, sys)
    pos = x(1:3); Rb = rpy2rot_matlab(x(4:6)); angles = x(7:9);
    lens = sys.link_lengths; off = sys.j1_offset(:);
    
    T_base = eye(4); 
    T_base(1:3,1:3) = Rb; 
    T_base(1:3,4) = pos(:);
    
    % Base 到 Joint 1
    T_j1 = T_base * [eye(3), off; 0 0 0 1];
    
    % 使用与 plan.jl / SpaceRobotPlanner3D_aligned 一致的纯Z轴旋转
    T_j2 = T_j1 * rotz_se3(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
    T_j3 = T_j2 * rotz_se3(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
    T_ee = T_j3 * rotz_se3(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];
    
    pts = [pos(:)'; 
           T_j1(1:3,4)'; 
           T_j2(1:3,4)'; 
           T_j3(1:3,4)'; 
           T_ee(1:3,4)'];
end

function T = rotz_l(th)
    c=cos(th); s=sin(th); T=[c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end

function T = rotz_se3(th)
    c = cos(th); s = sin(th);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end

function R = get_rotation_at(Rstack, idx)
    sz = size(Rstack);
    if numel(sz) == 2, R = Rstack;
    elseif sz(1) == 3, R = Rstack(:, :, idx);
    else, R = reshape(Rstack(idx, :, :), 3, 3);
    end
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

function R = eul2rotm(rpy)
    N = size(rpy, 1); R = zeros(3, 3, N);
    for i = 1:N, R(:, :, i) = rpy2rot_matlab(rpy(i, :)); end
end
