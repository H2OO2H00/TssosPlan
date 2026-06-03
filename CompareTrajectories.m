function CompareTrajectories(mat_filename)
    % CompareTrajectories('log_smooth_result.mat')
    % 读取 Julia 优化的结果，并与 RRT 原始路径对比
    
    clc; close all;
    
    % ==============================================================================
    % 1. 加载数据
    % ==============================================================================
    if nargin < 1
        mat_filename = 'log_smooth_result.mat';
    end
    
    if ~isfile(mat_filename)
        error('未找到文件: %s。请确保 Julia 脚本已成功运行。', mat_filename);
    end
    
    fprintf('正在加载: %s ...\n', mat_filename);
    data = load(mat_filename);
    
    % 提取变量
    % 注意：Julia 保存的 dict 结构在 MATLAB 中是 struct
    if isfield(data, 'log'), data = data.log; end % 兼容不同保存格式
    
    dof = double(data.dof);
    Time = double(data.Time);
    S = double(data.S);
    sol = data.sol;
    rrt_ref = data.rrt_ref; % [Time x 9] : [x,y,z, r,p,y, q1...q3] (已经缩放过)
    
    % 障碍物信息
    obs_list = data.obstacles;
    
    % 缩放还原因子
    SCALE = 1.0 / S;
    fprintf('缩放因子 S=%.2f, 绘图将放大 %.1f 倍还原真实尺寸。\n', S, SCALE);

    % ==============================================================================
    % 2. 解析 Julia 的解向量 (sol)
    % ==============================================================================
    % Julia 中变量顺序: 
    % all_vars = [vec(R_basic); vec(p_basic); vec(R); vec(c); vec(s); vec(x); vec(y); vec(z)]
    % 大小计算:
    % R_basic: Time * 9
    % p_basic: Time * 3
    % R:       Time * (dof+1) * 9
    % c:       Time * dof
    % s:       Time * dof
    % x, y, z: Time * (dof+1) * 3 (分开存储)
    
offset = 1;
    
    % --- 2.1 解析 R_basic (基座旋转) ---
    % Julia: R_basic[Time, 3, 3]
    len = Time * 9;
    % 正确读取顺序：[Time, 3, 3]
    R_raw = reshape(sol(offset:offset+len-1), [Time, 3, 3]);
    % 转换回 MATLAB 习惯的 [3, 3, Time]
    R_basic_val = permute(R_raw, [2, 3, 1]); 
    offset = offset + len;
    
    % --- 2.2 解析 p_basic (基座位置) ---
    % Julia: p_basic[Time, 3]
    % 数据流: X_all_times, Y_all_times, Z_all_times
    len = Time * 3;
    p_raw = reshape(sol(offset:offset+len-1), [Time, 3]);
    p_basic_sos = p_raw; % 这里的 p_raw 已经是 [Time x 3]，刚好可以直接用
    offset = offset + len;
    
    % --- 2.3 跳过 R (连杆旋转矩阵) ---
    len = Time * (dof+1) * 9;
    offset = offset + len;
    
    % --- 2.4 解析 c (cos theta) ---
    % Julia: c[Time, dof]
    len = Time * dof;
    c_raw = reshape(sol(offset:offset+len-1), [Time, dof]);
    c_sos = c_raw; % [Time x dof]
    offset = offset + len;
    
    % --- 2.5 解析 s (sin theta) ---
    % Julia: s[Time, dof]
    len = Time * dof;
    s_raw = reshape(sol(offset:offset+len-1), [Time, dof]);
    s_sos = s_raw; % [Time x dof]
    offset = offset + len;
    
    % 计算 SOS 优化后的关节角
    % 此时 c_sos 和 s_sos 每一列对应一个关节的时间序列，顺序是正确的
    q_sos = atan2(s_sos, c_sos); % [Time x dof]
    
    % --- 还原真实尺寸 ---
    p_rrt_real = rrt_ref(:, 1:3) * SCALE;
    p_sos_real = p_basic_sos * SCALE;
    
    q_rrt_real = rrt_ref(:, 7:end); 
    q_sos_real = q_sos;

    % ==============================================================================
    % 3. 可视化对比：基座位置 (XYZ)
    % ==============================================================================
    figure('Color', 'w', 'Position', [100, 100, 1000, 600], 'Name', 'Path Comparison');
    subplot(1, 2, 1); hold on; grid on; axis equal; view(3);
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    title('3D Path: RRT (Ref) vs SOS (Optimized)');
    
    % 画障碍物
    if isfield(data, 'obstacles')
       % Julia struct array 到 MATLAB 可能是 cell 或 struct array
       if iscell(obs_list)
           c_obs = obs_list{1}.center * SCALE;
           r_obs = obs_list{1}.radius * SCALE;
       else
           c_obs = obs_list(1).center * SCALE;
           r_obs = obs_list(1).radius * SCALE;
       end
       draw_sphere(c_obs, r_obs, [1 0.6 0.6], 0.3);
       text(c_obs(1), c_obs(2), c_obs(3)+r_obs+0.1, 'Obstacle');
    end
    
    % 画路径
    plot3(p_rrt_real(:,1), p_rrt_real(:,2), p_rrt_real(:,3), 'k--o', 'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', 'RRT (Raw)');
    plot3(p_sos_real(:,1), p_sos_real(:,2), p_sos_real(:,3), 'b-o', 'LineWidth', 2.5, 'MarkerFaceColor', 'b', 'MarkerSize', 4, 'DisplayName', 'SOS (Smooth)');
    
    legend('show', 'Location', 'best');
    view(135, 30);
    
    % ==============================================================================
    % 4. 可视化对比：关节角度 (Joint Angles)
    % ==============================================================================
    subplot(1, 2, 2);
    time_axis = 1:Time;
    colors = ['r', 'g', 'b'];
    
    hold on; grid on;
    title('Joint Angles Tracking');
    xlabel('Time Step'); ylabel('Angle (rad)');
    
    for k = 1:dof
        plot(time_axis, q_rrt_real(:,k), '--', 'Color', colors(k), 'LineWidth', 1.5, 'DisplayName', sprintf('J%d RRT', k));
        plot(time_axis, q_sos_real(:,k), '-',  'Color', colors(k), 'LineWidth', 2.5, 'DisplayName', sprintf('J%d SOS', k));
    end
    legend('show');
    
    % ==============================================================================
    % 5. 动画回放 (Animation)
    % ==============================================================================
    fprintf('按任意键开始动画回放...\n');
    % pause;
    
    figure('Color', 'w', 'Position', [150, 150, 800, 600], 'Name', 'Animation');
    hold on; grid on; axis equal; view(3);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    xlim([-1 4]); ylim([-2 2]); zlim([0 3]); % 根据实际场景调整
    
    % 画障碍物
    draw_sphere(c_obs, r_obs, [1 0.2 0.2], 0.4);
    
    h_base = []; h_arm = []; h_trail = [];
    trail_pts = [];
    
    % 简单的机械臂参数 (仅用于绘图示意)
    link_lens = [0.6, 0.6, 0.5]; 
    
    for t = 1:Time
        if ~isempty(h_base), delete(h_base); end
        if ~isempty(h_arm), delete(h_arm); end
        
        % 获取当前状态
        pos = p_sos_real(t, :);
        % 这里偷懒没解析 R_basic，直接画个球代表基座，或者用单位阵
        % 若要严谨，需要解析 sol 中的 R_basic
        R_curr = eye(3); 
        
        q_curr = q_sos_real(t, :);
        
        % 简单的 FK 计算 (用于绘图)
        [pts] = simple_fk(pos, R_curr, q_curr, link_lens);
        
        % 绘图
        h_base = plot3(pos(1), pos(2), pos(3), 'bs', 'MarkerSize', 10, 'MarkerFaceColor', 'c');
        h_arm  = plot3(pts(:,1), pts(:,2), pts(:,3), 'k-o', 'LineWidth', 3, 'MarkerFaceColor', 'y');
        
        % 轨迹留影
        trail_pts = [trail_pts; pts(end,:)]; %#ok<AGROW>
        if ~isempty(h_trail), delete(h_trail); end
        h_trail = plot3(trail_pts(:,1), trail_pts(:,2), trail_pts(:,3), 'm-', 'LineWidth', 1);
        
        title(sprintf('Time Step: %d / %d', t, Time));
        drawnow;
        pause(0.1);
    end
    fprintf('完成。\n');
end

% --- 辅助函数 ---

function draw_sphere(c, r, col, a)
    [x,y,z] = sphere(20);
    surf(x*r+c(1), y*r+c(2), z*r+c(3), 'FaceColor', col, 'FaceAlpha', a, 'EdgeColor', 'none');
end

function pts = simple_fk(base_pos, R_base, q, lens)
    % 这是一个简化的 FK，仅用于可视化连杆大致形态
    % 需与 SpaceRobotPlanner3D 中的 kinematics 保持一致
    % Base -> J1 (fixed) -> J2 (rot Z) -> J3 (rot Y) -> EE (rot Y)
    
    pts = zeros(4, 3);
    pts(1,:) = base_pos; % Joint 1 location (approx at base center for viz)
    
    % 简单的连杆向量累加 (注意：这里没有完全复刻复杂的 eul2rotm，仅做示意)
    % Link 1: Yaw (Z)
    vec1 = [cos(q(1))*lens(1), sin(q(1))*lens(1), 0];
    pts(2,:) = pts(1,:) + (R_base * vec1')';
    
    % Link 2: Pitch (Y) relative to L1
    % 这里简化：假设是在全局下的相对变化，仅作连通性展示
    % 严谨的 FK 请复制 SpaceRobotPlanner3D 的 getKinematics
    vec2 = [cos(q(1)+q(2))*lens(2), 0, sin(q(1)+q(2))*lens(2)]; 
    pts(3,:) = pts(2,:) + vec2; % 极简示意
    
    vec3 = [cos(q(1)+q(2)+q(3))*lens(3), 0, sin(q(1)+q(2)+q(3))*lens(3)];
    pts(4,:) = pts(3,:) + vec3;
end