function compare_vis_all(times)
%COMPARE_VIS_ALL  三种方法对比可视化: RRT + GCS + TSSOS

    if nargin < 1
        times = struct();
        times.rrt = NaN;
        times.gcs = NaN;
        times.tssos = NaN;
    end

    this_dir = fileparts(mfilename('fullpath'));
    cd(this_dir);

    addpath(this_dir);
    addpath(fullfile(this_dir, 'gcs'));

    cfg = config_shared();

    f_rrt   = fullfile(cfg.result_dir, 'rrt_result.mat');
    f_gcs   = fullfile(cfg.result_dir, 'gcs_result.mat');
    f_tssos = fullfile(cfg.result_dir, 'tssos_result.mat');

    if ~isfile(f_rrt),   error('缺少 %s，请先 run_rrt', f_rrt); end
    if ~isfile(f_gcs),   error('缺少 %s，请先 run_gcs', f_gcs); end
    if ~isfile(f_tssos), error('缺少 %s，请先 julia run_plan.jl', f_tssos); end

    fprintf('Loading comparison data...\n');
    load(f_rrt, 'rrt_path'); traj_path = rrt_path; d_rrt = state_to_data(traj_path, cfg.sys);
    load(f_gcs, 'traj');     d_gcs = state_to_data(traj, cfg.sys);
    d_tssos = state_from_tssos(f_tssos);

    fprintf('Computing forward kinematics...\n');
    d_rrt  = compute_ee_positions(d_rrt, cfg.sys);
    d_gcs  = compute_ee_positions(d_gcs, cfg.sys);
    d_tssos = compute_ee_positions(d_tssos, cfg.sys);

    d_safe_check = 0.05;
    c_rrt  = check_path_collision(d_rrt, cfg.sys, d_safe_check);
    c_gcs  = check_path_collision(d_gcs, cfg.sys, d_safe_check);
    c_tssos = check_path_collision(d_tssos, cfg.sys, d_safe_check);

    m_rrt  = compute_metrics(d_rrt);
    m_gcs  = compute_metrics(d_gcs);
    m_tssos = compute_metrics(d_tssos);

    fprintf('\n================================================================================\n');
    fprintf('  RRT vs GCS vs TSSOS — 完整对比\n');
    fprintf('  (Collision check: Base + End-Effector only, d_safe = %.2fm)\n', d_safe_check);
    fprintf('================================================================================\n');
    fprintf('Item                   | RRT          | GCS          | TSSOS\n');
    fprintf('----------------------|--------------|--------------|--------------\n');
    fprintf('Success                | %-12s | %-12s | %-12s\n', ...
        string(c_rrt.collision_free), ...
        string(c_gcs.collision_free), string(c_tssos.collision_free));
    fprintf('Base Path (m)          | %-12.4f | %-12.4f | %-12.4f\n', ...
        m_rrt.base_path, m_gcs.base_path, m_tssos.base_path);
    fprintf('EE Path (m)            | %-12.4f | %-12.4f | %-12.4f\n', ...
        m_rrt.ee_path, m_gcs.ee_path, m_tssos.ee_path);
    fprintf('Joint Smoothness       | %-12.2e | %-12.2e | %-12.2e\n', ...
        m_rrt.joint_smoothness, m_gcs.joint_smoothness, m_tssos.joint_smoothness);
    fprintf('Min Clearance (m)      | %-12.4f | %-12.4f | %-12.4f\n', ...
        c_rrt.min_margin, c_gcs.min_margin, c_tssos.min_margin);
    fprintf('Collision Violations   | %-12d | %-12d | %-12d\n', ...
        c_rrt.violations, c_gcs.violations, c_tssos.violations);
    if isnan(times.tssos)
        tssos_str = 'N/A';
    else
        tssos_str = sprintf('%.3f', times.tssos);
    end
    fprintf('Computation Time (s)   | %-12.3f | %-12.3f | %-12s\n', ...
        times.rrt, times.gcs, tssos_str);
    fprintf('================================================================================\n');

    vis_all_3(d_rrt, d_gcs, d_tssos, cfg, c_rrt, c_gcs, c_tssos, times);
end

function d = state_to_data(traj, sys)
    d = struct();
    d.pos = traj(:, 1:3);
    d.q = traj(:, 7:9);
    d.R = zeros(3, 3, size(traj, 1));
    for i = 1:size(traj, 1)
        d.R(:, :, i) = rpy2rot_matlab(traj(i, 4:6));
    end
end

function d = state_from_tssos(f_tssos)
    data = matfile(f_tssos);
    p_base = data.p_base;
    q_joints = data.q_joints;
    R_base = data.R_base;
    
    Time = size(p_base, 1);
    dof = size(q_joints, 2);
    
    traj = zeros(Time, 9);
    traj(:, 1:3) = p_base;
    traj(:, 7:9) = q_joints;
    
    identity_R = eye(3);
    for i = 1:Time
        Ri = zeros(3, 3);
        Ri(1,:) = R_base(i, 1, :);
        Ri(2,:) = R_base(i, 2, :);
        Ri(3,:) = R_base(i, 3, :);
        if any(isnan(Ri(:))) || any(isinf(Ri(:)))
            Ri = identity_R;
        end
        if det(Ri) < 0.5
            Ri = identity_R;
        end
        rpy = rot_mat_to_rpy(Ri);
        if any(isnan(rpy)) || any(isinf(rpy))
            rpy = [0, 0, 0];
        end
        traj(i, 4:6) = rpy;
    end
    
    d = struct();
    d.pos = traj(:, 1:3);
    d.q = traj(:, 7:9);
    d.R = zeros(3, 3, Time);
    for i = 1:Time
        d.R(:, :, i) = rpy2rot_matlab(traj(i, 4:6));
    end
end

function rpy = rot_mat_to_rpy(R)
    R = squeeze(R);
    R = reshape(R, [3, 3]);
    
    if size(R, 1) ~= 3 || size(R, 2) ~= 3
        rpy = [0, 0, 0];
        return;
    end
    
    sy = sqrt(R(1,1)^2 + R(2,1)^2);
    singular = sy < 1e-6;
    
    if ~singular
        rpy(1) = atan2(R(3,2), R(3,3));
        rpy(2) = atan2(-R(3,1), sy);
        rpy(3) = atan2(R(2,1), R(1,1));
    else
        rpy(1) = atan2(-R(2,3), R(2,2));
        rpy(2) = atan2(-R(3,1), sy);
        rpy(3) = 0;
    end
end

function d = compute_ee_positions(d, sys)
    N = size(d.pos, 1);
    d.ee_pos = zeros(N, 3);
    lens = sys.link_lengths;
    off = sys.j1_offset(:);

    for i = 1:N
        pos = d.pos(i, :);
        Rb = d.R(:, :, i);
        angles = d.q(i, :);

        if any(isnan(pos)) || any(isnan(angles(:))) || any(isnan(Rb(:)))
            d.ee_pos(i, :) = pos;
            continue;
        end

        T_base = eye(4);
        T_base(1:3, 1:3) = Rb;
        T_base(1:3, 4) = pos(:);

        T_j1 = T_base * [eye(3), off; 0 0 0 1];
        T_j2 = T_j1 * rotz_se3_cmp(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
        T_j3 = T_j2 * rotz_se3_cmp(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
        T_ee = T_j3 * rotz_se3_cmp(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];

        d.ee_pos(i, :) = T_ee(1:3, 4)';
    end
end

function coll = check_path_collision(d, sys, d_safe)
    coll = struct();
    coll.min_margin = Inf;
    coll.violations = 0;
    coll.collision_free = true;
    coll.base_violations = 0;
    coll.ee_violations = 0;

    obs = config_shared().obstacles;
    n_obs = size(obs, 1);

    has_ee = isfield(d, 'ee_pos') && ~isempty(d.ee_pos);

    for i = 1:size(d.pos, 1)
        base_pos = d.pos(i, :);
        ee_pos = base_pos;
        if has_ee
            ee_pos = d.ee_pos(i, :);
        end

        for j = 1:n_obs
            obs_center = obs(j, 1:3);
            obs_radius = obs(j, 4);
            r = obs_radius + d_safe;

            base_dist = norm(base_pos - obs_center) - r;
            if base_dist < coll.min_margin
                coll.min_margin = base_dist;
            end
            if base_dist < 0
                coll.violations = coll.violations + 1;
                coll.base_violations = coll.base_violations + 1;
                coll.collision_free = false;
            end

            ee_dist = norm(ee_pos - obs_center) - r;
            if ee_dist < coll.min_margin
                coll.min_margin = ee_dist;
            end
            if ee_dist < 0
                coll.violations = coll.violations + 1;
                coll.ee_violations = coll.ee_violations + 1;
                coll.collision_free = false;
            end
        end
    end
end

function metrics = compute_metrics(d)
    metrics = struct();

    base_path = 0;
    for i = 2:size(d.pos, 1)
        base_path = base_path + norm(d.pos(i, :) - d.pos(i-1, :));
    end
    metrics.base_path = base_path;

    ee_path = 0;
    if isfield(d, 'ee_pos') && ~isempty(d.ee_pos)
        for i = 2:size(d.ee_pos, 1)
            ee_path = ee_path + norm(d.ee_pos(i, :) - d.ee_pos(i-1, :));
        end
    else
        ee_path = base_path;
    end
    metrics.ee_path = ee_path;

    joint_smooth = 0;
    for i = 2:(size(d.q, 1)-1)
        acc = d.q(i+1, :) - 2*d.q(i, :) + d.q(i-1, :);
        joint_smooth = joint_smooth + norm(acc)^2;
    end
    metrics.joint_smoothness = joint_smooth;
end

function vis_all_3(d_rrt, d_gcs, d_tssos, cfg, c_rrt, c_gcs, c_tssos, times)
    figure('Name', 'RRT vs GCS vs TSSOS', 'Color', 'w', 'Position', [20 20 1500 900]);

    colors = struct();
    colors.rrt = [0.2, 0.7, 0.3];
    colors.gcs = [0.93, 0.69, 0.13];
    colors.tssos = [0.1, 0.35, 0.9];

    subplot(2, 3, [1 2]);
    hold on; grid on; box on;
    plot3(d_rrt.pos(:, 1), d_rrt.pos(:, 2), d_rrt.pos(:, 3), '--', ...
        'Color', colors.rrt, 'LineWidth', 1.5, 'DisplayName', 'RRT');
    plot3(d_gcs.pos(:, 1), d_gcs.pos(:, 2), d_gcs.pos(:, 3), '-', ...
        'Color', colors.gcs, 'LineWidth', 1.5, 'DisplayName', 'GCS');
    plot3(d_tssos.pos(:, 1), d_tssos.pos(:, 2), d_tssos.pos(:, 3), '-o', ...
        'Color', colors.tssos, 'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'TSSOS');

    plot_obstacles(cfg.obstacles);
    plot3(cfg.q_start(1), cfg.q_start(2), cfg.q_start(3), 'go', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
    plot3(cfg.q_goal(1), cfg.q_goal(2), cfg.q_goal(3), 'r*', 'MarkerSize', 12, 'LineWidth', 2);

    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('Base Trajectory Comparison');
    legend('Location', 'best');
    axis equal; view(3);

    subplot(2, 3, 3);
    hold on; grid on;
    margins = [c_rrt.min_margin, c_gcs.min_margin, c_tssos.min_margin];
    bar(margins);
    set(gca, 'XTick', [1 2 3], 'XTickLabel', {'RRT', 'GCS', 'TSSOS'});
    ylabel('Min Clearance (m)');
    title('Collision Safety Margin');
    yline(0, 'r--', 'LineWidth', 1.5);

    subplot(2, 3, 4);
    hold on; grid on;
    t_rrt = linspace(0, 1, size(d_rrt.q, 1));
    t_gcs = linspace(0, 1, size(d_gcs.q, 1));
    t_tssos = linspace(0, 1, size(d_tssos.q, 1));
    plot(t_rrt, d_rrt.q, '--', 'Color', colors.rrt, 'LineWidth', 1.2);
    plot(t_gcs, d_gcs.q, '-', 'Color', colors.gcs, 'LineWidth', 1.2);
    plot(t_tssos, d_tssos.q, '-o', 'Color', colors.tssos, 'LineWidth', 1.2, 'MarkerSize', 3);
    xlabel('Normalized Time'); ylabel('Joint Angle (rad)');
    title('Joint Angles');
    legend({'RRT q1', 'RRT q2', 'RRT q3', 'GCS q1', 'GCS q2', 'GCS q3', 'TSSOS q1', 'TSSOS q2', 'TSSOS q3'}, ...
        'Location', 'best', 'NumColumns', 3);

    subplot(2, 3, 5);
    hold on; grid on;
    if isnan(times.tssos)
        tssos_time = 0;
        tssos_label = 'TSSOS: N/A (Julia)';
    else
        tssos_time = times.tssos;
        tssos_label = sprintf('TSSOS: %.2fs', times.tssos);
    end
    bar([times.rrt, times.gcs, tssos_time]);
    set(gca, 'XTickLabel', {'RRT', 'GCS', 'TSSOS'});
    ylabel('Time (s)');
    title('Computation Time');
    text(2.5, max([times.rrt, times.gcs, tssos_time]) * 0.5, tssos_label, 'HorizontalAlignment', 'center');

    subplot(2, 3, 6);
    hold on; grid on; box on;
    if isfield(d_rrt, 'ee_pos') && ~isempty(d_rrt.ee_pos)
        plot3(d_rrt.ee_pos(:, 1), d_rrt.ee_pos(:, 2), d_rrt.ee_pos(:, 3), '--', ...
            'Color', colors.rrt, 'LineWidth', 1.5, 'DisplayName', 'RRT');
        plot3(d_gcs.ee_pos(:, 1), d_gcs.ee_pos(:, 2), d_gcs.ee_pos(:, 3), '-', ...
            'Color', colors.gcs, 'LineWidth', 1.5, 'DisplayName', 'GCS');
        plot3(d_tssos.ee_pos(:, 1), d_tssos.ee_pos(:, 2), d_tssos.ee_pos(:, 3), '-o', ...
            'Color', colors.tssos, 'LineWidth', 1.5, 'MarkerSize', 3, 'DisplayName', 'TSSOS');
        plot_obstacles(cfg.obstacles);
    else
        title('End-Effector Trajectory (N/A)');
    end

    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('End-Effector Trajectory');
    legend('Location', 'best');
    axis equal; view(3);

    fprintf('\nVisualization complete.\n');
end

function plot_obstacles(obstacles)
    n_obs = size(obstacles, 1);
    for i = 1:n_obs
        [X, Y, Z] = sphere(20);
        X = X * obstacles(i, 4) + obstacles(i, 1);
        Y = Y * obstacles(i, 4) + obstacles(i, 2);
        Z = Z * obstacles(i, 4) + obstacles(i, 3);
        surf(X, Y, Z, 'FaceColor', [0.8 0.2 0.2], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    end
end

function R = rpy2rot_matlab(rpy)
    r = rpy(1); p = rpy(2); y = rpy(3);
    Rr = [1 0 0; 0 cos(r) -sin(r); 0 sin(r) cos(r)];
    Rp = [cos(p) 0 sin(p); 0 1 0; -sin(p) 0 cos(p)];
    Ry = [cos(y) -sin(y) 0; sin(y) cos(y) 0; 0 0 1];
    R = Ry * Rp * Rr;
end

function T = rotz_se3_cmp(theta)
    c = cos(theta); s = sin(theta);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end
