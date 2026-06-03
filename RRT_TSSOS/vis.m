function CompareResults_Bezier_V2()
    % ====================================================================
    % Space Robot Path Planning Comparison (Fixed Obstacle Vis)
    % ====================================================================
    clc; clear; close all;
    
    % --- Settings ---
    file_rrt   = 'rrt_path_for_julia.mat';   % RRT 数据文件
    file_tssos = 'log_optimized_result.mat'; % TSSOS 优化结果
    num_eval   = 100; % 曲线平滑采样点数

    % 1. 加载数据
    fprintf('Loading Data...\n');
    [d_rrt, d_tssos, sys] = load_data_robust(file_rrt, file_tssos);

    % 2. 生成贝塞尔曲线优化轨迹 (Bezier Baseline)
    fprintf('Computing Bezier Optimization Baseline...\n');
    d_bezier = compute_bezier_trajectory(d_rrt, num_eval);

    % 3. 重采样数据
    d_tssos_res = resample_trajectory(d_tssos, num_eval);
    d_rrt_res   = resample_trajectory(d_rrt, num_eval);

    % 4. 计算正运动学 (FK)
    fprintf('Calculating Kinematics...\n');
    ee_rrt    = calc_fk_batch(d_rrt_res, sys);
    ee_bezier = calc_fk_batch(d_bezier, sys);
    ee_tssos  = calc_fk_batch(d_tssos_res, sys);

    % 5. 计算指标
    metrics.rrt    = calc_metrics(d_rrt_res, ee_rrt);
    metrics.bezier = calc_metrics(d_bezier, ee_bezier);
    metrics.tssos  = calc_metrics(d_tssos_res, ee_tssos);
    
    print_table(metrics);

    % ====================================================================
    % 6. 可视化 (增强障碍物显示)
    % ====================================================================
    
    s_rrt = {'g--', 'LineWidth', 1, 'DisplayName', 'RRT (Raw)'};
    s_bez = {'m-',  'LineWidth', 2, 'DisplayName', 'Bezier (Geom)'};
    s_opt = {'b-o', 'LineWidth', 2, 'MarkerSize', 4, 'DisplayName', 'TSSOS (Phys)'};

    % --- Figure 1: 3D 空间轨迹 ---
    figure('Name', 'Spatial Comparison', 'Color', 'w', 'Position', [50, 50, 1400, 600]);
    
    % Subplot 1: 基座轨迹
    subplot(1, 2, 1); hold on; grid on; axis equal; view(45, 30);
    title('Base Trajectory', 'FontSize', 14);
    
    % [核心修改] 强制绘制障碍物
    draw_obstacles(sys.obs); 
    
    plot3(d_rrt_res.pos(:,1), d_rrt_res.pos(:,2), d_rrt_res.pos(:,3), s_rrt{:});
    plot3(d_bezier.pos(:,1), d_bezier.pos(:,2), d_bezier.pos(:,3), s_bez{:});
    plot3(d_tssos_res.pos(:,1), d_tssos_res.pos(:,2), d_tssos_res.pos(:,3), s_opt{:});
    
    xlabel('X'); ylabel('Y'); zlabel('Z'); legend('Location', 'best');

    % Subplot 2: 末端轨迹
    subplot(1, 2, 2); hold on; grid on; axis equal; view(45, 30);
    title('End-Effector Trajectory', 'FontSize', 14);
    
    % [核心修改] 强制绘制障碍物
    draw_obstacles(sys.obs);
    
    plot3(ee_rrt(:,1), ee_rrt(:,2), ee_rrt(:,3), s_rrt{:});
    plot3(ee_bezier(:,1), ee_bezier(:,2), ee_bezier(:,3), s_bez{:});
    plot3(ee_tssos(:,1), ee_tssos(:,2), ee_tssos(:,3), s_opt{:});
    
    goal = ee_tssos(end,:);
    plot3(goal(1), goal(2), goal(3), 'kp', 'MarkerFaceColor', 'r', 'MarkerSize', 12, 'DisplayName', 'Target');
    xlabel('X'); ylabel('Y'); zlabel('Z'); legend('Location', 'best');

    % --- Figure 2: 平滑度分析 ---
    figure('Name', 'Smoothness Analysis', 'Color', 'w', 'Position', [150, 150, 1000, 400]);
    acc_rrt = sum(diff(d_rrt_res.q, 2).^2, 2);
    acc_bez = sum(diff(d_bezier.q, 2).^2, 2);
    acc_opt = sum(diff(d_tssos_res.q, 2).^2, 2);
    
    hold on; grid on; box on;
    title('Joint Acceleration Energy (Smoothness Proxy)', 'FontSize', 14);
    plot(smooth(acc_rrt,5), 'g-', 'Color', [0.7 0.9 0.7], 'LineWidth', 1, 'DisplayName', 'RRT Noise');
    plot(acc_bez, 'm-', 'LineWidth', 2, 'DisplayName', 'Bezier');
    plot(acc_opt, 'b-', 'LineWidth', 2, 'DisplayName', 'TSSOS');
    set(gca, 'YScale', 'log'); legend;
    xlabel('Time Step'); ylabel('Sum Squared Accel');
end

% ====================================================================
% 增强的障碍物绘制函数
% ====================================================================
function draw_obstacles(obs)
    if isempty(obs)
        warning('No obstacles data found to draw!');
        return;
    end
    
    % 使用更精细的球体
    [x, y, z] = sphere(30);
    
    for i = 1:size(obs, 1)
        % 兼容 [x, y, z, r] 格式
        c = obs(i, 1:3);
        r = obs(i, 4);
        
        % 绘制深红色半透明球体
        surf(x*r + c(1), y*r + c(2), z*r + c(3), ...
             'FaceColor', [0.8 0.1 0.1], ... % 深红
             'FaceAlpha', 0.3, ...           % 不透明度 0.3
             'EdgeColor', 'none', ...
             'FaceLighting', 'gouraud');
    end
    
    % 确保光照存在
    if isempty(findobj(gca, 'Type', 'Light'))
        light('Position', [1 1 1], 'Style', 'infinite');
        lighting gouraud;
        material dull;
    end
end

% ====================================================================
% 数据加载 (增强鲁棒性)
% ====================================================================
function [d_r, d_o, sys] = load_data_robust(f_r, f_o)
    if ~exist(f_r, 'file'), error('Missing RRT file'); end
    if ~exist(f_o, 'file'), error('Missing TSSOS file'); end
    
    raw_r = load(f_r);
    raw_o = load(f_o);
    
    % 1. RRT Path
    if isfield(raw_r, 'rrt_path'), p = raw_r.rrt_path; else, p = raw_r.FinalPath; end
    d_r.pos = p(:, 1:3);
    d_r.q   = p(:, 7:9);
    N = size(p, 1);
    d_r.R = zeros(3, 3, N);
    for i=1:N, d_r.R(:,:,i) = rpy2rot_matlab(p(i,4:6)); end
    
    % 2. TSSOS Path
    if isfield(raw_o, 'p_base')
        d_o.pos = raw_o.p_base;
        d_o.q   = raw_o.q_joints;
        R_temp  = raw_o.R_base;
    else
        d_o.pos = raw_o.log.p_base;
        d_o.q   = raw_o.log.q_joints;
        R_temp  = raw_o.log.R_base;
    end
    sz = size(R_temp);
    if length(sz)==3 && sz(1)~=3, d_o.R = permute(R_temp, [2,3,1]); else, d_o.R = R_temp; end
    
    % 3. Obstacles (关键修复点：尝试所有可能的变量名)
    sys.obs = [];
    if isfield(raw_r, 'obs_info')
        sys.obs = raw_r.obs_info;
    elseif isfield(raw_r, 'obstacles')
        sys.obs = raw_r.obstacles;
    elseif isfield(raw_r, 'Obstacle')
        sys.obs = raw_r.Obstacle;
    elseif isfield(raw_o, 'obstacles') % 也许在 TSSOS 文件里
        sys.obs = raw_o.obstacles;
    end
    
    if isempty(sys.obs)
        warning('Could not find obstacle data in files. Plotting without obstacles.');
    else
        fprintf('Found %d obstacles.\n', size(sys.obs, 1));
    end
    
    sys.link_lengths = [0.5, 0.5, 0.5];
    sys.base_dim = [0.5, 0.4, 0.3];
end

% ====================================================================
% 其他核心函数 (保持不变)
% ====================================================================
function traj = compute_bezier_trajectory(d_ref, num_points)
    n_ctrl = size(d_ref.pos, 1);
    t = linspace(0, 1, num_points)';
    B = zeros(num_points, n_ctrl);
    n = n_ctrl - 1;
    for i = 0:n
        B(:, i+1) = nchoosek(n, i) .* (t.^i) .* ((1-t).^(n-i));
    end
    traj.pos = B * d_ref.pos;
    traj.q = B * d_ref.q;
    rpy_ref = rotm2eul(d_ref.R); 
    rpy_bez = B * rpy_ref;
    traj.R = eul2rotm(rpy_bez);
end

function m = calc_metrics(d, ee)
    m.len_base = sum(sqrt(sum(diff(d.pos).^2, 2)));
    m.len_ee   = sum(sqrt(sum(diff(ee).^2, 2)));
    acc_q = diff(d.q, 2);
    m.smooth_q = mean(sum(acc_q.^2, 2));
end

function d_new = resample_trajectory(d, num)
    N = size(d.pos, 1);
    if N == num, d_new = d; return; end
    d_new.pos = interp1(1:N, d.pos, linspace(1, N, num));
    d_new.q   = interp1(1:N, d.q,   linspace(1, N, num));
    rpy = rotm2eul(d.R);
    rpy_new = interp1(1:N, rpy, linspace(1, N, num));
    d_new.R = eul2rotm(rpy_new);
end

function ee_traj = calc_fk_batch(data, sys)
    N = size(data.pos, 1);
    ee_traj = zeros(N, 3);
    l = sys.link_lengths;
    offset_x = sys.base_dim(1) / 2.0; 
    for i = 1:N
        T = eye(4);
        T(1:3, 1:3) = data.R(:, :, i);
        T(1:3, 4)   = data.pos(i, :)';
        T = T * [eye(3), [offset_x; 0; 0]; 0 0 0 1]; 
        q = data.q(i, :);
        T = T * dh_mat(l(1), pi/2, 0, q(1));
        T = T * dh_mat(l(2), 0,    0, q(2));
        T = T * dh_mat(l(3), 0,    0, q(3));
        ee_traj(i, :) = T(1:3, 4)';
    end
end

function T = dh_mat(a, alpha, d, theta)
    ct = cos(theta); st = sin(theta);
    ca = cos(alpha); sa = sin(alpha);
    T = [ct -st*ca st*sa a*ct; st ct*ca -ct*sa a*st; 0 sa ca d; 0 0 0 1];
end

function R = rpy2rot_matlab(rpy)
    Rx = [1 0 0; 0 cos(rpy(1)) -sin(rpy(1)); 0 sin(rpy(1)) cos(rpy(1))];
    Ry = [cos(rpy(2)) 0 sin(rpy(2)); 0 1 0; -sin(rpy(2)) 0 cos(rpy(2))];
    Rz = [cos(rpy(3)) -sin(rpy(3)) 0; sin(rpy(3)) cos(rpy(3)) 0; 0 0 1];
    R = Rz * Ry * Rx;
end

function R = eul2rotm(rpy) 
    N = size(rpy, 1);
    R = zeros(3,3,N);
    for i=1:N, R(:,:,i) = rpy2rot_matlab(rpy(i,:)); end
end

function print_table(m)
    fprintf('\n==============================================================\n');
    fprintf('%-15s | %-12s | %-12s | %-12s\n', 'Metric', 'RRT', 'Bezier', 'TSSOS');
    fprintf('----------------|--------------|--------------|--------------\n');
    fprintf('Base Length (m) | %-12.4f | %-12.4f | %-12.4f\n', m.rrt.len_base, m.bezier.len_base, m.tssos.len_base);
    fprintf('EE Length (m)   | %-12.4f | %-12.4f | %-12.4f\n', m.rrt.len_ee, m.bezier.len_ee, m.tssos.len_ee);
    fprintf('Smoothness (J)  | %-12.2e | %-12.2e | %-12.2e\n', m.rrt.smooth_q, m.bezier.smooth_q, m.tssos.smooth_q);
    fprintf('==============================================================\n');
end