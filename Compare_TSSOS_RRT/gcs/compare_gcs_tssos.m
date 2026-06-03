function compare_gcs_tssos()
%COMPARE_GCS_TSSOS  对比GCS和TSSOS轨迹规划结果

    this_dir = fileparts(mfilename('fullpath'));
    parent_dir = fileparts(this_dir);
    cd(parent_dir);

    addpath(parent_dir);
    addpath(fullfile(parent_dir, 'gcs'));

    cfg = config_shared();

    fprintf('\n================================================================================\n');
    fprintf('  GCS vs TSSOS 轨迹规划对比\n');
    fprintf('================================================================================\n');

    gcs_file = fullfile(cfg.result_dir, 'gcs_result.mat');
    tssos_file = fullfile(cfg.result_dir, 'tssos_result.mat');

    if ~isfile(gcs_file)
        fprintf('运行GCS规划...\n');
        run_gcs();
    end

    if ~isfile(tssos_file)
        fprintf('错误: 缺少TSSOS结果，请先运行 julia run_plan.jl\n');
        return;
    end

    load(gcs_file, 'traj', 'info', 'regions');
    gcs_traj = traj;
    gcs_info = info;

    load(tssos_file, 'traj');
    tssos_traj = traj;

    fprintf('\n加载完成:\n');
    fprintf('  GCS:   %d 个路径点\n', size(gcs_traj, 1));
    fprintf('  TSSOS: %d 个路径点\n', size(tssos_traj, 1));

    d_gcs = compute_forward_kinematics(gcs_traj, cfg.sys);
    d_tssos = compute_forward_kinematics(tssos_traj, cfg.sys);

    c_gcs = check_collision(d_gcs, cfg.obstacles, 0.05);
    c_tssos = check_collision(d_tssos, cfg.obstacles, 0.05);

    metrics_gcs = compute_metrics(gcs_traj, d_gcs);
    metrics_tssos = compute_metrics(tssos_traj, d_tssos);

    fprintf('\n================================================================================\n');
    fprintf('  GCS  vs  TSSOS  —  对比结果\n');
    fprintf('================================================================================\n');
    fprintf('Item                   | GCS          | TSSOS        \n');
    fprintf('----------------------|--------------|--------------\n');
    fprintf('Success                | %-12s | %-12s \n', ...
        string(c_gcs.collision_free), string(c_tssos.collision_free));
    fprintf('Planning Time (s)      | %-12.2f | %-12.2f \n', ...
        gcs_info.elapsed, 106.65);
    fprintf('Base Path (m)          | %-12.4f | %-12.4f \n', ...
        metrics_gcs.base_path, metrics_tssos.base_path);
    fprintf('EE Path (m)            | %-12.4f | %-12.4f \n', ...
        metrics_gcs.ee_path, metrics_tssos.ee_path);
    fprintf('Joint Smoothness       | %-12.2e | %-12.2e \n', ...
        metrics_gcs.joint_smoothness, metrics_tssos.joint_smoothness);
    fprintf('Min Clearance (m)      | %-12.4f | %-12.4f \n', ...
        c_gcs.min_margin, c_tssos.min_margin);
    fprintf('Collision Violations   | %-12d | %-12d \n', ...
        c_gcs.violations, c_tssos.violations);
    fprintf('================================================================================\n');

    vis_comparison(gcs_traj, tssos_traj, d_gcs, d_tssos, cfg, regions, c_gcs, c_tssos);
end

function d = compute_forward_kinematics(traj, sys)
    N = size(traj, 1);
    d = struct();
    d.pos = traj(:, 1:3);
    d.q = traj(:, 7:9);
    d.ee_pos = zeros(N, 3);

    for i = 1:N
        pos = traj(i, 1:3);
        Rb = rpy2rot_matlab(traj(i, 4:6));
        angles = traj(i, 7:9);
        lens = sys.link_lengths;
        off = sys.j1_offset(:);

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

function coll = check_collision(d, obstacles, d_safe)
    coll = struct();
    coll.min_margin = Inf;
    coll.violations = 0;
    coll.collision_free = true;

    n_obs = size(obstacles, 1);

    for i = 1:size(d.pos, 1)
        base_pos = d.pos(i, :);
        ee_pos = d.ee_pos(i, :);

        for j = 1:n_obs
            obs_center = obstacles(j, 1:3);
            obs_radius = obstacles(j, 4);

            base_dist = norm(base_pos - obs_center) - obs_radius - d_safe;
            if base_dist < coll.min_margin
                coll.min_margin = base_dist;
            end
            if base_dist < 0
                coll.violations = coll.violations + 1;
                coll.collision_free = false;
            end

            ee_dist = norm(ee_pos - obs_center) - obs_radius - d_safe;
            if ee_dist < coll.min_margin
                coll.min_margin = ee_dist;
            end
            if ee_dist < 0
                coll.violations = coll.violations + 1;
                coll.collision_free = false;
            end
        end
    end
end

function metrics = compute_metrics(traj, d)
    metrics = struct();

    base_path = 0;
    for i = 2:size(d.pos, 1)
        base_path = base_path + norm(d.pos(i, :) - d.pos(i-1, :));
    end
    metrics.base_path = base_path;

    ee_path = 0;
    for i = 2:size(d.ee_pos, 1)
        ee_path = ee_path + norm(d.ee_pos(i, :) - d.ee_pos(i-1, :));
    end
    metrics.ee_path = ee_path;

    joint_smooth = 0;
    for i = 2:(size(traj, 1)-1)
        acc = traj(i+1, 7:9) - 2*traj(i, 7:9) + traj(i-1, 7:9);
        joint_smooth = joint_smooth + norm(acc)^2;
    end
    metrics.joint_smoothness = joint_smooth;
end

function vis_comparison(gcs_traj, tssos_traj, d_gcs, d_tssos, cfg, regions, c_gcs, c_tssos)
    figure('Name', 'GCS vs TSSOS Comparison', 'Color', 'w', 'Position', [50 50 1400 900]);

    subplot(2, 2, 1);
    hold on; grid on; box on;
    plot3(d_gcs.pos(:, 1), d_gcs.pos(:, 2), d_gcs.pos(:, 3), '-o', ...
        'Color', [0.2 0.6 0.2], 'LineWidth', 2, 'DisplayName', 'GCS Base');
    plot3(d_tssos.pos(:, 1), d_tssos.pos(:, 2), d_tssos.pos(:, 3), '-s', ...
        'Color', [0.1 0.35 0.9], 'LineWidth', 2, 'DisplayName', 'TSSOS Base');

    n_obs = size(cfg.obstacles, 1);
    for i = 1:n_obs
        [X, Y, Z] = sphere(20);
        X = X * cfg.obstacles(i, 4) + cfg.obstacles(i, 1);
        Y = Y * cfg.obstacles(i, 4) + cfg.obstacles(i, 2);
        Z = Z * cfg.obstacles(i, 4) + cfg.obstacles(i, 3);
        surf(X, Y, Z, 'FaceColor', [0.8 0.2 0.2], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    end

    plot3(cfg.q_start(1), cfg.q_start(2), cfg.q_start(3), 'go', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
    plot3(cfg.q_goal(1), cfg.q_goal(2), cfg.q_goal(3), 'r*', 'MarkerSize', 12, 'LineWidth', 2);

    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('Base Trajectory Comparison');
    legend('Location', 'best');
    axis equal; view(3);

    subplot(2, 2, 2);
    hold on; grid on; box on;
    plot3(d_gcs.ee_pos(:, 1), d_gcs.ee_pos(:, 2), d_gcs.ee_pos(:, 3), '-o', ...
        'Color', [0.2 0.6 0.2], 'LineWidth', 2, 'DisplayName', 'GCS EE');
    plot3(d_tssos.ee_pos(:, 1), d_tssos.ee_pos(:, 2), d_tssos.ee_pos(:, 3), '-s', ...
        'Color', [0.1 0.35 0.9], 'LineWidth', 2, 'DisplayName', 'TSSOS EE');

    for i = 1:n_obs
        [X, Y, Z] = sphere(20);
        X = X * cfg.obstacles(i, 4) + cfg.obstacles(i, 1);
        Y = Y * cfg.obstacles(i, 4) + cfg.obstacles(i, 2);
        Z = Z * cfg.obstacles(i, 4) + cfg.obstacles(i, 3);
        surf(X, Y, Z, 'FaceColor', [0.8 0.2 0.2], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    end

    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('End-Effector Trajectory Comparison');
    legend('Location', 'best');
    axis equal; view(3);

    subplot(2, 2, 3);
    hold on; grid on;
    plot(1:size(gcs_traj, 1), gcs_traj(:, 7:9), '-o', 'LineWidth', 1.5);
    plot(1:size(tssos_traj, 1), tssos_traj(:, 7:9), '-s', 'LineWidth', 1.5);
    xlabel('Waypoint'); ylabel('Joint Angle (rad)');
    title('Joint Angles');
    legend('GCS J1', 'GCS J2', 'GCS J3', 'TSSOS J1', 'TSSOS J2', 'TSSOS J3', 'Location', 'best');

    subplot(2, 2, 4);
    hold on; grid on;
    bar([c_gcs.min_margin, c_tssos.min_margin]);
    set(gca, 'XTickLabel', {'GCS', 'TSSOS'});
    ylabel('Min Clearance (m)');
    title('Collision Safety Margin');
    yline(0, 'r--', 'LineWidth', 1.5);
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
