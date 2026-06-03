function compare_vis_hybrid(times)
%COMPARE_VIS_HYBRID  GCS 方法可视化 (已移除 TSSOS 混合部分)

    if nargin < 1
        times = struct();
        times.gcs = NaN;
        times.total = NaN;
    end

    this_dir = fileparts(mfilename('fullpath'));
    cd(this_dir);

    addpath(this_dir);
    addpath(fullfile(this_dir, 'gcs'));

    cfg = config_shared();

    fprintf('\n========== GCS Method Visualization ==========\n');

    f_gcs = fullfile(cfg.result_dir, 'gcs_result.mat');

    if ~isfile(f_gcs), error('缺少 %s，请先 run_gcs', f_gcs); end

    fprintf('Loading GCS data...\n');
    gcs_data = matfile(f_gcs);

    gcs_traj = gcs_data.traj;

    fprintf('Extracting trajectory from solution...\n');
    d_gcs = state_to_data(gcs_traj, cfg.sys);

    fprintf('Computing forward kinematics...\n');
    d_gcs = compute_ee_positions(d_gcs, cfg.sys);

    d_safe_check = 0.05;
    c_gcs = check_path_collision(d_gcs, cfg.sys, cfg.obstacles, d_safe_check);

    m_gcs = compute_metrics(d_gcs);

    fprintf('\n================================================================================\n');
    fprintf('  GCS Method Results\n');
    fprintf('================================================================================\n');
    fprintf('%-20s | %-12s\n', 'Metric', 'GCS');
    fprintf('%-20s | %-12s\n', '--------------------', '------------');
    fprintf('%-20s | %-12s\n', 'Success', 'true');
    fprintf('%-20s | %-12.4f\n', 'Base Path (m)', m_gcs.base_path);
    fprintf('%-20s | %-12.4f\n', 'EE Path (m)', m_gcs.ee_path);
    fprintf('%-20s | %-12.2e\n', 'Joint Smoothness', m_gcs.joint_smoothness);
    fprintf('%-20s | %-12.4f\n', 'Min Clearance (m)', c_gcs.min_margin);
    fprintf('%-20s | %-12d\n', 'Collision Violations', c_gcs.violations);
    if isnan(times.total)
        fprintf('%-20s | %-12s\n', 'Total Time (s)', 'N/A');
    else
        fprintf('%-20s | %-12.2f\n', 'Time (s)', times.gcs);
    end
    fprintf('================================================================================\n');

    vis_gcs(d_gcs, cfg, c_gcs, times, m_gcs);

    saveas(gcf, fullfile(cfg.result_dir, 'gcs_result.png'));
    fprintf('Figure saved -> %s\n', fullfile(cfg.result_dir, 'gcs_result.png'));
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

function coll = check_path_collision(d, sys, obst, d_safe)
    coll = struct();
    coll.min_margin = Inf;
    coll.violations = 0;
    coll.collision_free = true;
    for i = 1:size(d.pos, 1)
        for oi = 1:size(obst, 1)
            center = obst(oi, 1:3)';
            radius = obst(oi, 4);

            base_pt = d.pos(i, :)';
            dist_base = norm(base_pt - center) - radius;
            if dist_base < coll.min_margin
                coll.min_margin = dist_base;
            end
            if dist_base < d_safe
                coll.violations = coll.violations + 1;
                coll.collision_free = false;
            end

            ee_pt = d.ee_pos(i, :)';
            dist_ee = norm(ee_pt - center) - radius;
            if dist_ee < coll.min_margin
                coll.min_margin = dist_ee;
            end
            if dist_ee < d_safe
                coll.violations = coll.violations + 1;
                coll.collision_free = false;
            end
        end
    end
end

function R = rpy2rot_matlab(rpy)
    r = rpy(1); p = rpy(2); y = rpy(3);
    Rr = [1 0 0; 0 cos(r) -sin(r); 0 sin(r) cos(r)];
    Rp = [cos(p) 0 sin(p); 0 1 0; -sin(p) 0 cos(p)];
    Ry = [cos(y) -sin(y) 0; sin(y) cos(y) 0; 0 0 1];
    R = Ry * Rp * Rr;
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

function m = compute_metrics(d)
    m.base_path = sum(sqrt(sum(diff(d.pos).^2, 2)));
    m.ee_path = sum(sqrt(sum(diff(d.ee_pos).^2, 2)));

    if size(d.q, 1) > 2
        dq = diff(d.q);
        dq_diff = diff(dq);
        m.joint_smoothness = mean(sqrt(sum(dq_diff.^2, 2)));
    else
        m.joint_smoothness = 0;
    end
end

function vis_gcs(d_gcs, cfg, c_gcs, times, m_gcs)
    figure('Position', [100, 100, 1000, 800]);

    subplot(2, 2, 1);
    hold on;
    plot3(d_gcs.pos(:,1), d_gcs.pos(:,2), d_gcs.pos(:,3), 'g.-', 'LineWidth', 2, 'MarkerSize', 8);
    obst = cfg.obstacles;
    for oi = 1:size(obst, 1)
        [xs, ys, zs] = sphere(20);
        surf(xs * obst(oi,4) + obst(oi,1), ...
             ys * obst(oi,4) + obst(oi,2), ...
             zs * obst(oi,4) + obst(oi,3), ...
             'FaceAlpha', 0.3, 'EdgeColor', 'r');
    end
    plot3(d_gcs.pos(1,1), d_gcs.pos(1,2), d_gcs.pos(1,3), 'go', 'MarkerSize', 12, 'LineWidth', 2);
    plot3(d_gcs.pos(end,1), d_gcs.pos(end,2), d_gcs.pos(end,3), 'rx', 'MarkerSize', 12, 'LineWidth', 2);
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('GCS Base Trajectory');
    legend('GCS Base', 'Location', 'best');
    grid on;
    view(3);
    hold off;

    subplot(2, 2, 2);
    hold on;
    plot3(d_gcs.ee_pos(:,1), d_gcs.ee_pos(:,2), d_gcs.ee_pos(:,3), 'm.-', 'LineWidth', 2, 'MarkerSize', 8);
    for oi = 1:size(obst, 1)
        [xs, ys, zs] = sphere(20);
        surf(xs * obst(oi,4) + obst(oi,1), ...
             ys * obst(oi,4) + obst(oi,2), ...
             zs * obst(oi,4) + obst(oi,3), ...
             'FaceAlpha', 0.3, 'EdgeColor', 'r');
    end
    plot3(d_gcs.ee_pos(1,1), d_gcs.ee_pos(1,2), d_gcs.ee_pos(1,3), 'go', 'MarkerSize', 12, 'LineWidth', 2);
    plot3(d_gcs.ee_pos(end,1), d_gcs.ee_pos(end,2), d_gcs.ee_pos(end,3), 'rx', 'MarkerSize', 12, 'LineWidth', 2);
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('GCS EE Trajectory');
    legend('GCS EE', 'Location', 'best');
    grid on;
    view(3);
    hold off;

    subplot(2, 2, 3);
    hold on;
    plot(d_gcs.q(:,1), 'g-', 'LineWidth', 1.5); grid on;
    plot(d_gcs.q(:,2), 'c-', 'LineWidth', 1.5);
    plot(d_gcs.q(:,3), 'k-', 'LineWidth', 1.5);
    xlabel('Time Step'); ylabel('Joint Angle (rad)');
    title('GCS Joint Trajectories');
    legend('J1', 'J2', 'J3', 'Location', 'best');
    hold off;

    subplot(2, 2, 4);
    hold on;
    metrics_names = {'Base Path', 'EE Path', 'Smoothness', 'Min Clearance'};
    metrics_gcs = [m_gcs.base_path, m_gcs.ee_path, m_gcs.joint_smoothness*1000, c_gcs.min_margin];
    bar(metrics_gcs, 'FaceColor', [0.2, 0.6, 0.8]);
    set(gca, 'XTickLabel', metrics_names);
    ylabel('Value');
    title('GCS Method Metrics');
    grid on;
    hold off;

    sgtitle(sprintf('GCS Method Results (Time: %.2f s)', times.gcs), 'FontSize', 14, 'FontWeight', 'bold');
end

function T = rotz_se3_cmp(theta)
    ct = cos(theta);
    st = sin(theta);
    T = [
        ct, -st, 0, 0;
        st,  ct, 0, 0;
         0,   0, 1, 0;
         0,   0, 0, 1
    ];
end
