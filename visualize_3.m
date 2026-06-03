function visualize_3(filename, save_video, video_name)
% visualize_3
%   3.jl (batch_test_fixed) 求解结果的完美可视化
%   对接 log_fixed_base_3_12.mat
%
% 用法:
%   visualize_3();                                    % 默认加载 log_fixed_base_3_12.mat
%   visualize_3('log_fixed_base_3_12.mat');
%   visualize_3('log_fixed_base_3_12.mat', true, 'demo.mp4');
%
% 与 visualize_space_robot.m 的差异:
%   - 修正 base->joint1 偏移 = [0.5, 0, 0] (T_base_offset 还原)
%   - 完整绘制 3 个球形障碍物 (按 S 还原坐标)
%   - 静态绘制起点/终点 base 位姿 + 终点末端目标球
%   - 基座轨迹折线 + 末端轨迹累积
%   - 第二 figure 绘制 q_joints(t) 与 theta_target 参考线
%   - 可选 MP4 录制

    if nargin < 1 || isempty(filename), filename = 'log_fixed_base_3_12.mat'; end
    if nargin < 2 || isempty(save_video), save_video = false; end
    if nargin < 3 || isempty(video_name), video_name = 'visualize_3.mp4'; end

    if ~isfile(filename)
        error('File %s not found! 请先在 Julia 中运行 3.jl 生成结果。', filename);
    end

    %% 1. 加载并还原数据
    data = load(filename);

    if isfield(data, 'S'), S = double(data.S); else, S = 0.1; end
    SCALE = 1.0 / S;

    if ~isfield(data, 'p_base'), error('Missing field: p_base'); end
    if ~isfield(data, 'q_joints'), error('Missing field: q_joints'); end
    if ~isfield(data, 'R_base'), error('Missing field: R_base'); end

    p_base   = data.p_base;        % [T,3]，3.jl 中已 ./S，物理米
    q_joints = data.q_joints;      % [T, dof]
    R_traj   = normalize_R(data.R_base, size(p_base, 1));   % -> [T,3,3]

    T_steps = size(p_base, 1);
    dof     = size(q_joints, 2);

    % 障碍物：3.jl 中 center/radius 仍是 S 缩放
    obs_list = parse_obstacles(data, SCALE);

    % 起止位姿
    %   X_base_start  : base 初始位姿，平移按 S 缩放
    %   X_end_target  : **末端执行器**目标位姿 (3.jl 中如此命名)，平移按 S 缩放
    %   base 目标位姿在 .mat 中没有直接给出, 用最终轨迹点 p_base(end), R_traj(end) 作为 visual proxy
    has_start  = isfield(data, 'X_base_start');
    has_ee_goal = isfield(data, 'X_end_target');
    if has_start
        X_start = data.X_base_start;
        X_start(1:3, 4) = X_start(1:3, 4) * SCALE;
    end
    if has_ee_goal
        X_ee_goal = data.X_end_target;
        X_ee_goal(1:3, 4) = X_ee_goal(1:3, 4) * SCALE;
    end

    % base 目标 (用轨迹末态作为期望姿态的视觉代理)
    X_base_goal = eye(4);
    X_base_goal(1:3, 1:3) = squeeze(R_traj(T_steps, :, :));
    X_base_goal(1:3, 4)   = p_base(T_steps, :)';

    % 目标关节角（用于第二 figure 参考线）
    if isfield(data, 'theta_target')
        theta_target = double(data.theta_target(:))';
    else
        theta_target = [];
    end

    %% 2. 系统参数 (与 3.jl 完全一致, 已 SCALE 还原)
    sys.link_lens = [0.5, 0.5, 0.5];    % a*SCALE
    sys.j1_offset = [0.5, 0.0, 0.0];    % T_base_offset 还原
    sys.base_dim  = [0.5, 0.4, 0.3];    % 视觉用基座盒尺寸
    sys.base_r    = 0.35;               % basic_r * SCALE
    sys.safe_margin = 1.1;              % 与 3.jl 一致
    sys.num_check_points = 3;           % 每段连杆采样 3 个点 (alpha=0,0.5,1.0)

    %% 3. 主 figure 初始化
    fig = figure('Name', 'Visualize 3.jl - Space Robot Trajectory', ...
                 'Color', 'w', 'Position', [80 80 1280 820]);
    ax = axes('Parent', fig);
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
    view(ax, 135, 25);
    xlabel(ax, 'X (m)'); ylabel(ax, 'Y (m)'); zlabel(ax, 'Z (m)');
    light('Parent', ax, 'Position', [5 5 10], 'Style', 'local');
    light('Parent', ax, 'Position', [-5 -5 5], 'Style', 'local');
    lighting(ax, 'gouraud'); material(ax, 'dull');

    % 视野自适应
    pts_all = p_base;
    if has_ee_goal, pts_all = [pts_all; X_ee_goal(1:3,4)']; end
    if has_start,   pts_all = [pts_all; X_start(1:3,4)'];   end
    for k = 1:numel(obs_list)
        pts_all = [pts_all; obs_list(k).center(:)']; %#ok<AGROW>
    end
    margin = 0.6;
    xlim(ax, [min(pts_all(:,1))-margin, max(pts_all(:,1))+margin]);
    ylim(ax, [min(pts_all(:,2))-margin, max(pts_all(:,2))+margin]);
    zlim(ax, [min(pts_all(:,3))-margin, max(pts_all(:,3))+margin]);

    %% 4. 静态元素
    % 4.1 障碍物 (保存 surf 句柄, 用于碰撞高亮)
    N_obs = numel(obs_list);
    h_obs = gobjects(1, N_obs);
    h_obs_label = gobjects(1, N_obs);
    for k = 1:N_obs
        h_obs(k) = draw_sphere(obs_list(k).center, obs_list(k).radius, ...
                               [0.85 0.25 0.25], 0.30);
        h_obs_label(k) = text(obs_list(k).center(1), obs_list(k).center(2), ...
             obs_list(k).center(3) + obs_list(k).radius + 0.15, ...
             sprintf('Obs%d', k), 'Color', [0.6 0 0], ...
             'FontSize', 10, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'center');
    end

    % 4.2 起点 base 位姿（半透明绿盒 + 坐标轴）
    if has_start
        draw_pose_marker(X_start, sys.base_dim, [0.2 0.8 0.3], 0.18, 0.3, 'Base Start');
    end

    % 4.3 终点 base 位姿（半透明黄盒，使用最终轨迹点）
    draw_pose_marker(X_base_goal, sys.base_dim, [0.95 0.85 0.1], 0.18, 0.3, 'Base End');

    % 4.4 末端执行器目标 (X_end_target) -- 橙色五角星
    if has_ee_goal
        ee_goal = X_ee_goal(1:3, 4)';
        plot3(ee_goal(1), ee_goal(2), ee_goal(3), 'p', ...
              'MarkerSize', 18, 'MarkerFaceColor', [1 0.5 0], ...
              'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
        text(ee_goal(1), ee_goal(2), ee_goal(3) + 0.2, 'EE Goal', ...
             'Color', [0.85 0.4 0], 'FontSize', 10, ...
             'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    end

    % 4.5 基座轨迹折线
    plot3(ax, p_base(:,1), p_base(:,2), p_base(:,3), '-', ...
          'Color', [0 0.6 0.9], 'LineWidth', 1.8);
    plot3(ax, p_base(:,1), p_base(:,2), p_base(:,3), 'o', ...
          'MarkerSize', 4, 'MarkerFaceColor', [0 0.6 0.9], ...
          'MarkerEdgeColor', 'none');

    %% 5. 动画对象
    h_base = patch('Parent', ax, 'Vertices', [], ...
                   'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; ...
                             2 3 7 6; 3 4 8 7; 4 1 5 8], ...
                   'FaceColor', [0.25 0.45 0.85], 'FaceAlpha', 0.85, ...
                   'EdgeColor', 'k', 'LineWidth', 0.5);

    h_links = plot3(ax, NaN, NaN, NaN, '-', ...
                    'Color', [0.15 0.15 0.15], 'LineWidth', 4.5);
    h_joints_pts = plot3(ax, NaN, NaN, NaN, 'o', ...
                    'MarkerSize', 7, 'MarkerFaceColor', [1 1 1], ...
                    'MarkerEdgeColor', 'k', 'LineWidth', 1.2);

    h_ee_trail = plot3(ax, NaN, NaN, NaN, '-', ...
                       'Color', [0.95 0.2 0.6], 'LineWidth', 1.8);

    num_frames = 5;
    h_frames = gobjects(1, num_frames);
    for i = 1:num_frames
        h_frames(i) = hgtransform('Parent', ax);
        plot3(h_frames(i), [0 0.18], [0 0],    [0 0],    'r', 'LineWidth', 2);
        plot3(h_frames(i), [0 0],    [0 0.18], [0 0],    'g', 'LineWidth', 2);
        plot3(h_frames(i), [0 0],    [0 0],    [0 0.18], 'b', 'LineWidth', 2);
    end

    title_str = title(ax, '');

    %% 6. 视频写入器
    vw = [];
    if save_video
        try
            vw = VideoWriter(video_name, 'MPEG-4');
            vw.FrameRate = 20; vw.Quality = 95;
            open(vw);
            fprintf('开始录制视频: %s\n', video_name);
        catch ME
            warning('视频创建失败: %s。将仅显示动画。', ME.message);
            vw = [];
        end
    end

    %% 7. 动画循环
    ee_hist = zeros(0, 3);
    ee_target_pos = []; if has_ee_goal, ee_target_pos = X_ee_goal(1:3,4)'; end

    % 碰撞日志
    %   base_dist (T,N_obs)  : ||p_base - c_obs|| - (r_obs + r_base)*safe_margin
    %                          <0  => violate base avoidance
    %   link_dist (T,N_obs)  : min over link checkpoints of [d - r_obs*safe_margin]
    %                          <0  => violate link avoidance
    base_dist_log  = inf(T_steps, max(N_obs, 1));
    link_dist_log  = inf(T_steps, max(N_obs, 1));
    base_collide_log = false(T_steps, max(N_obs, 1));
    link_collide_log = false(T_steps, max(N_obs, 1));

    % 碰撞高亮显示对象 (基座/连杆段在碰撞时变红)
    base_normal_color = [0.25 0.45 0.85];
    base_alarm_color  = [0.95 0.10 0.10];
    link_normal_color = [0.15 0.15 0.15];
    link_alarm_color  = [0.95 0.10 0.10];

    h_collide_text = text(ax, 0, 0, 0, '', 'Color', [0.85 0.0 0.0], ...
                          'FontSize', 12, 'FontWeight', 'bold', ...
                          'BackgroundColor', [1 1 1 0.6]);

    for t = 1:T_steps
        pos = p_base(t, :);
        q   = q_joints(t, :);
        R_b = squeeze(R_traj(t, :, :));

        % 正交化校正（避免数值漂移）
        [U, ~, V] = svd(R_b);
        R_b = U * diag([1, 1, det(U*V')]) * V';

        % 5 帧 FK
        frames = get_robot_frames(pos, R_b, q, sys);

        % 基座盒
        set(h_base, 'Vertices', get_box_vertices(pos, R_b, sys.base_dim));

        % 连杆折线 + 关节点 (从 base 中心 -> j1_root -> j1 -> j2 -> ee)
        pts = cat(1, frames.t);
        set(h_links, 'XData', pts(:,1), 'YData', pts(:,2), 'ZData', pts(:,3));
        set(h_joints_pts, 'XData', pts(:,1), 'YData', pts(:,2), 'ZData', pts(:,3));

        % 坐标系
        for i = 1:num_frames
            set(h_frames(i), 'Matrix', frames(i).T);
        end

        % 末端轨迹累积
        ee_pos = frames(end).t;
        ee_hist = [ee_hist; ee_pos]; %#ok<AGROW>
        set(h_ee_trail, 'XData', ee_hist(:,1), ...
                        'YData', ee_hist(:,2), ...
                        'ZData', ee_hist(:,3));

        % --- 碰撞检测 ---
        any_base_collide = false;
        any_link_collide = false;
        collide_msg_parts = {};
        for k = 1:N_obs
            c_o = obs_list(k).center(:)';
            r_o = obs_list(k).radius;

            % 基座: 不等式  ||p_base - c|| - (r_base + r_obs)*margin >= 0
            base_thresh = (sys.base_r + r_o) * sys.safe_margin;
            d_base = norm(pos - c_o) - base_thresh;
            base_dist_log(t, k) = d_base;
            base_collide_log(t, k) = d_base < 0;
            if base_collide_log(t, k)
                any_base_collide = true;
                collide_msg_parts{end+1} = sprintf('Base x Obs%d (d=%.3f)', k, d_base); %#ok<AGROW>
            end

            % 连杆: 沿 3 段连杆 num_check_points 个采样点
            min_link_d = inf;
            % frames(2..5).t 对应 j1_root, j1, j2, ee
            % 连杆 k (k=1..3) 从 frames(k+1) 到 frames(k+2)
            for li = 1:dof
                p_a = frames(li+1).t;
                p_b = frames(li+2).t;
                for pi = 0:(sys.num_check_points-1)
                    if sys.num_check_points == 1
                        a = 0;
                    else
                        a = pi / (sys.num_check_points - 1);
                    end
                    chk = p_a + a * (p_b - p_a);
                    d = norm(chk - c_o) - r_o * sys.safe_margin;
                    if d < min_link_d, min_link_d = d; end
                end
            end
            link_dist_log(t, k) = min_link_d;
            link_collide_log(t, k) = min_link_d < 0;
            if link_collide_log(t, k)
                any_link_collide = true;
                collide_msg_parts{end+1} = sprintf('Link x Obs%d (d=%.3f)', k, min_link_d); %#ok<AGROW>
            end

            % 颜色: 任一类型碰到该 obs => 高亮深红+不透明
            if base_collide_log(t, k) || link_collide_log(t, k)
                set(h_obs(k), 'FaceColor', [0.95 0.05 0.05], 'FaceAlpha', 0.85);
            else
                set(h_obs(k), 'FaceColor', [0.85 0.25 0.25], 'FaceAlpha', 0.30);
            end
        end

        % 基座/连杆颜色
        if any_base_collide
            set(h_base, 'FaceColor', base_alarm_color);
        else
            set(h_base, 'FaceColor', base_normal_color);
        end
        if any_link_collide
            set(h_links, 'Color', link_alarm_color);
        else
            set(h_links, 'Color', link_normal_color);
        end

        % 屏幕碰撞文本
        if any_base_collide || any_link_collide
            msg = ['COLLISION: ', strjoin(collide_msg_parts, ' | ')];
            xl = xlim(ax); yl = ylim(ax); zl = zlim(ax);
            set(h_collide_text, 'Position', [xl(1)+0.1, yl(2)-0.1, zl(2)-0.1], ...
                                'String', msg);
        else
            set(h_collide_text, 'String', '');
        end

        % 标题
        if ~isempty(ee_target_pos)
            ee_err = norm(ee_pos - ee_target_pos);
            base_title = sprintf( ...
                'Step %d / %d   |   EE = [%.3f, %.3f, %.3f]   |   ||EE - Goal|| = %.4f m', ...
                t, T_steps, ee_pos(1), ee_pos(2), ee_pos(3), ee_err);
        else
            base_title = sprintf('Step %d / %d', t, T_steps);
        end
        if any_base_collide || any_link_collide
            base_title = [base_title, '   |   COLLISION!'];
        else
            base_title = [base_title, '   |   Safe'];
        end
        set(title_str, 'String', base_title);

        drawnow;

        if ~isempty(vw)
            try
                writeVideo(vw, getframe(fig));
            catch ME
                warning('视频帧写入失败: %s', ME.message);
                vw = [];
            end
        end

        pause(0.05);
    end

    if ~isempty(vw) && isvalid(vw)
        close(vw);
        fprintf('视频已保存: %s\n', video_name);
    end

    %% 8. 第二 figure: 关节角曲线
    fig2 = figure('Name', 'Joint Angles vs Time', 'Color', 'w', ...
                  'Position', [120 100 900 700]);
    for k = 1:dof
        subplot(dof, 1, k);
        plot(1:T_steps, q_joints(:,k), '-o', ...
             'Color', [0 0.45 0.74], 'LineWidth', 1.6, ...
             'MarkerFaceColor', [0 0.45 0.74], 'MarkerSize', 4);
        hold on; grid on; box on;
        if ~isempty(theta_target) && k <= numel(theta_target)
            yline(theta_target(k), '--', sprintf('target = %.3f', theta_target(k)), ...
                  'Color', [0.85 0.33 0.1], 'LineWidth', 1.4, ...
                  'LabelHorizontalAlignment', 'left');
        end
        ylabel(sprintf('q_%d (rad)', k));
        if k == 1
            title('Joint Angles Trajectory (3.jl batch\_test\_fixed)');
        end
        if k == dof
            xlabel('Time Step');
        end
        xlim([1, T_steps]);
    end

    %% 9. 第三 figure: 碰撞距离 vs 时间
    if N_obs > 0
        fig3 = figure('Name', 'Collision Distance vs Time', 'Color', 'w', ...
                      'Position', [160 120 1000 700]); %#ok<NASGU>

        % 上: base 与每个 obs 的余量 (>=0 安全)
        subplot(2, 1, 1); hold on; grid on; box on;
        clr = lines(N_obs);
        for k = 1:N_obs
            plot(1:T_steps, base_dist_log(:,k), '-o', ...
                 'Color', clr(k,:), 'LineWidth', 1.6, ...
                 'MarkerFaceColor', clr(k,:), 'MarkerSize', 4, ...
                 'DisplayName', sprintf('Base - Obs%d', k));
        end
        yline(0, 'k--', 'safe = 0', 'LineWidth', 1.2);
        title('Base Avoidance Slack:  ||p\_base - c|| - (r\_base + r\_obs)\cdot margin');
        xlabel('Time Step'); ylabel('Distance Slack (m)');
        legend('Location', 'best');
        xlim([1, T_steps]);

        % 下: link 与每个 obs 的最小余量
        subplot(2, 1, 2); hold on; grid on; box on;
        for k = 1:N_obs
            plot(1:T_steps, link_dist_log(:,k), '-s', ...
                 'Color', clr(k,:), 'LineWidth', 1.6, ...
                 'MarkerFaceColor', clr(k,:), 'MarkerSize', 4, ...
                 'DisplayName', sprintf('Link - Obs%d', k));
        end
        yline(0, 'k--', 'safe = 0', 'LineWidth', 1.2);
        title('Link Avoidance Slack:  min over checkpoints of ||p\_chk - c|| - r\_obs\cdot margin');
        xlabel('Time Step'); ylabel('Distance Slack (m)');
        legend('Location', 'best');
        xlim([1, T_steps]);
    end

    %% 10. 终端摘要 + 碰撞日志
    fprintf('\n================ Visualization Summary ================\n');
    fprintf('File          : %s\n', filename);
    fprintf('Time steps    : %d   |   DOF: %d   |   S = %.3f\n', T_steps, dof, S);
    fprintf('Base start    : [%.4f, %.4f, %.4f]\n', p_base(1,:));
    fprintf('Base end      : [%.4f, %.4f, %.4f]\n', p_base(end,:));
    if ~isempty(ee_target_pos)
        fprintf('Final EE      : [%.4f, %.4f, %.4f]\n', ee_pos);
        fprintf('Goal EE       : [%.4f, %.4f, %.4f]\n', ee_target_pos);
        fprintf('||EE-Goal||   : %.6e m\n', norm(ee_pos - ee_target_pos));
    end

    if N_obs > 0
        fprintf('\n--- Collision Check (safe_margin = %.2f) ---\n', sys.safe_margin);
        n_base_violate = sum(any(base_collide_log, 2));
        n_link_violate = sum(any(link_collide_log, 2));
        fprintf('Steps with BASE  collision: %d / %d\n', n_base_violate, T_steps);
        fprintf('Steps with LINK  collision: %d / %d\n', n_link_violate, T_steps);

        if n_base_violate > 0 || n_link_violate > 0
            fprintf('\nPer-step details (only violating steps shown):\n');
            for t = 1:T_steps
                bc = find(base_collide_log(t,:));
                lc = find(link_collide_log(t,:));
                if ~isempty(bc) || ~isempty(lc)
                    parts = {};
                    if ~isempty(bc)
                        parts{end+1} = ['base->Obs' regexprep(num2str(bc), '\s+', ',Obs')]; %#ok<AGROW>
                    end
                    if ~isempty(lc)
                        parts{end+1} = ['link->Obs' regexprep(num2str(lc), '\s+', ',Obs')]; %#ok<AGROW>
                    end
                    fprintf('  t=%2d  %s\n', t, strjoin(parts, '  |  '));
                end
            end
        else
            fprintf('All %d steps PASSED collision check.\n', T_steps);
        end

        fprintf('\nMin slack over trajectory:\n');
        for k = 1:N_obs
            fprintf('  Obs%d: base_min=%+.4f m   link_min=%+.4f m\n', ...
                k, min(base_dist_log(:,k)), min(link_dist_log(:,k)));
        end
    end
    fprintf('=======================================================\n');
end

% =====================================================================
% Helpers
% =====================================================================

function R_out = normalize_R(R_in, T_steps)
%NORMALIZE_R 把 R_base 转成 [T, 3, 3]
    sz = size(R_in);
    if numel(sz) == 3 && sz(1) == T_steps && sz(2) == 3 && sz(3) == 3
        R_out = R_in;
    elseif numel(sz) == 3 && sz(1) == 3 && sz(2) == 3
        R_out = permute(R_in, [3, 1, 2]);
    elseif numel(sz) == 3 && sz(3) == T_steps && sz(1) == 3 && sz(2) == 3
        R_out = permute(R_in, [3, 1, 2]);
    else
        warning('R_base 维度异常 (%s)，使用单位矩阵代替。', mat2str(sz));
        R_out = repmat(reshape(eye(3), 1, 3, 3), T_steps, 1, 1);
    end
end

function obs_list = parse_obstacles(data, SCALE)
%PARSE_OBSTACLES 解析 Julia 导出的 obstacles，统一返回 struct 数组
    obs_list = struct('center', {}, 'radius', {});
    if ~isfield(data, 'obstacles'), return; end
    obs_raw = data.obstacles;

    if isstruct(obs_raw)
        N = numel(obs_raw);
        for i = 1:N
            obs_list(i).center = double(obs_raw(i).center(:))' * SCALE;
            obs_list(i).radius = double(obs_raw(i).radius) * SCALE;
        end
    elseif iscell(obs_raw)
        N = numel(obs_raw);
        for i = 1:N
            d = obs_raw{i};
            obs_list(i).center = double(d.center(:))' * SCALE;
            obs_list(i).radius = double(d.radius) * SCALE;
        end
    else
        warning('Unknown obstacles format, skip drawing.');
    end
end

function frames = get_robot_frames(base_pos, base_R, q, sys)
%GET_ROBOT_FRAMES 5 帧 FK: base, j1_root, j1, j2, ee
    rotz  = @(th) [cos(th) -sin(th) 0 0; sin(th) cos(th) 0 0; 0 0 1 0; 0 0 0 1];
    trans = @(p)  [eye(3) p(:); 0 0 0 1];

    T_base = eye(4);
    T_base(1:3, 1:3) = base_R;
    T_base(1:3, 4)   = base_pos(:);

    % T_base_offset (不旋转，只平移到第一个关节根部)
    T_j1root = T_base * trans(sys.j1_offset);

    % 第 1 关节绕 z
    T_j1 = T_j1root * rotz(q(1)) * trans([sys.link_lens(1); 0; 0]);
    % 第 2 关节
    T_j2 = T_j1     * rotz(q(2)) * trans([sys.link_lens(2); 0; 0]);
    % 第 3 关节 -> ee
    T_ee = T_j2     * rotz(q(3)) * trans([sys.link_lens(3); 0; 0]);

    frames(1).T = T_base;   frames(1).t = T_base(1:3, 4)';
    frames(2).T = T_j1root; frames(2).t = T_j1root(1:3, 4)';
    frames(3).T = T_j1;     frames(3).t = T_j1(1:3, 4)';
    frames(4).T = T_j2;     frames(4).t = T_j2(1:3, 4)';
    frames(5).T = T_ee;     frames(5).t = T_ee(1:3, 4)';
end

function verts = get_box_vertices(center, R, dims)
    dx = dims(1)/2; dy = dims(2)/2; dz = dims(3)/2;
    local = [-dx -dy -dz;  dx -dy -dz;  dx  dy -dz; -dx  dy -dz; ...
             -dx -dy  dz;  dx -dy  dz;  dx  dy  dz; -dx  dy  dz]';
    verts = (center(:) + R * local)';
end

function h = draw_sphere(c, r, col, alpha)
    [xs, ys, zs] = sphere(28);
    h = surf(xs*r + c(1), ys*r + c(2), zs*r + c(3), ...
         'FaceColor', col, 'FaceAlpha', alpha, ...
         'EdgeColor', 'none', 'FaceLighting', 'gouraud');
end

function draw_pose_marker(T, dim, col, box_alpha, axis_len, label)
%DRAW_POSE_MARKER 在位姿 T 处画一个半透明盒子 + 三色坐标轴 + 文本
    R = T(1:3, 1:3); p = T(1:3, 4)';
    V = get_box_vertices(p, R, dim);
    F = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    patch('Vertices', V, 'Faces', F, ...
          'FaceColor', col, 'FaceAlpha', box_alpha, ...
          'EdgeColor', col*0.5, 'LineWidth', 0.8);

    % 三色坐标轴
    o  = p;
    ex = p + (R * [axis_len; 0; 0])';
    ey = p + (R * [0; axis_len; 0])';
    ez = p + (R * [0; 0; axis_len])';
    plot3([o(1) ex(1)], [o(2) ex(2)], [o(3) ex(3)], 'r-', 'LineWidth', 2);
    plot3([o(1) ey(1)], [o(2) ey(2)], [o(3) ey(3)], 'g-', 'LineWidth', 2);
    plot3([o(1) ez(1)], [o(2) ez(2)], [o(3) ez(3)], 'b-', 'LineWidth', 2);

    if nargin >= 6 && ~isempty(label)
        text(p(1), p(2), p(3) + dim(3)/2 + 0.12, label, ...
             'Color', col*0.6, 'FontSize', 11, 'FontWeight', 'bold', ...
             'HorizontalAlignment', 'center');
    end
end
