function save_robot_animation(mat_filename)
    % save_robot_animation('log_sanity_6_1.mat')
    % 功能：读取轨迹数据，绘制障碍物，播放并保存为 GIF 和 MP4 视频。
    
    clc; close all;
    
    % ================= 配置区域 =================
    GIF_FILENAME = 'robot_animation.gif';
    MP4_FILENAME = 'robot_animation.mp4';
    DELAY_TIME = 0.1; % 帧间隔 (秒)
    
    % 视频/GIF 是否开启保存 (调试时可设为 false 加快速度)
    SAVE_VIDEO = true; 
    % ===========================================

    % 1. 加载数据
    if nargin < 1
        files = dir('log_*.mat');
        if isempty(files), error('未找到 .mat 文件'); end
        [~,idx] = sort([files.datenum]);
        mat_filename = files(idx(end)).name;
    end
    fprintf('正在加载数据: %s ...\n', mat_filename);
    data = load(mat_filename);
    
    % 处理数据结构的兼容性 (直接 data 还是 data.log)
    if isfield(data, 'log'), log = data.log; else, log = data; end
    
    % 获取缩放因子并计算反向缩放 (恢复真实世界尺寸)
    if isfield(log, 'S'), S = double(log.S); else, S = 0.1; end
    SCALE = 1.0 / S; 
    
    dof = double(log.dof);
    Time = double(log.Time);
    sol = log.sol;
    
    % 读取关键位姿
    has_target = isfield(log, 'X_end_target') && isfield(log, 'X_base_start');
    if has_target
        X_target_real = log.X_end_target; 
        X_target_real(1:3,4) = X_target_real(1:3,4) * SCALE; % 缩放位移
        
        X_start_real = log.X_base_start; 
        X_start_real(1:3,4) = X_start_real(1:3,4) * SCALE;   % 缩放位移
    else
        X_target_real = eye(4); X_start_real = eye(4);
    end

    % 2. 数据解析 (Reshape & Permute)
    % 解析优化变量 sol 向量
    offset = 1;
    
    % 2.1 解析 R_basic (基座旋转)
    len = Time * 9;
    R_basic_vals = permute(reshape(sol(offset : offset + len - 1), [Time, 3, 3]), [2, 3, 1]); 
    offset = offset + len;
    
    % 2.2 解析 p_basic (基座位置)
    len = Time * 3;
    p_basic_vals = reshape(sol(offset : offset + len - 1), [Time, 3])' * SCALE;
    offset = offset + len;
    
    % 跳过 R (连杆旋转矩阵，不需要画图，只需关节角)
    offset = offset + Time * (dof + 1) * 9; 
    
    % 2.3 解析关节角 (cos, sin) -> theta
    len = Time * dof;
    c_raw = reshape(sol(offset:offset+len-1), [Time, dof]); offset = offset + len;
    s_raw = reshape(sol(offset:offset+len-1), [Time, dof]); offset = offset + len;
    theta_traj = atan2(s_raw', c_raw'); 

    % 3. 定义物理参数 (DH 参数)
    % 注意：这里 DH.a 也需要根据 SCALE 还原回真实长度
    % 假设 Julia 中 D_H_A_list = 0.5 * S，那么真实长度应该是 0.5
    DH.a = repmat(0.5, 1, dof); 
    DH.alpha = zeros(1, dof);
    DH.d = zeros(1, dof);
    DH.theta = zeros(1, dof);
    T_base_offset = eye(4); 
    T_base_offset(1,4) = 1.0; % 基座本身长度也可能需要 scale，但在你的代码里它是固定的

    % ===========================================
    % 4. 初始化绘图环境
    % ===========================================
    f = figure('Color', 'w', 'Position', [100, 100, 1280, 720]);
    hold on; grid on; axis equal; box on;
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    view(135, 30); % 调整视角
    
    % 自动调整坐标轴范围 (可选)
    axis([-2 18 -5 10 -2 15]); % 根据你的 huge error 暂时调大一点，正常情况应小一点
    
    % 灯光效果 (让球体更有立体感)
    light('Position', [10 10 20], 'Style', 'local');
    lighting gouraud;

    % --- 4.1 绘制障碍物 (新增关键部分) ---
    if isfield(log, 'obstacles')
        obs_data = log.obstacles;
        % 处理 Struct Array 或 单个 Struct 的情况
        num_obs = length(obs_data);
        fprintf('检测到 %d 个障碍物，正在绘制...\n', num_obs);
        
        for i = 1:num_obs
            % Julia 保存的是 center=[x;y;z] (列向量或行向量)
            % 必须乘以 SCALE 还原真实世界坐标
            if iscell(obs_data) % 有时 MAT 读取会变成 cell
                c = obs_data{i}.center * SCALE;
                r = obs_data{i}.radius * SCALE;
            else
                c = obs_data(i).center * SCALE;
                r = obs_data(i).radius * SCALE;
            end
            
            % 绘制红色半透明球体代表障碍物
            draw_sphere(c, r, 'r', 0.4); 
            
            % 可选：画个文字标记
            text(c(1), c(2), c(3)+r+0.2, ['Obs ' num2str(i)], 'Color', 'r', 'FontSize', 8);
        end
    else
        fprintf('未检测到障碍物信息。\n');
    end

    % --- 4.2 绘制目标和起点 ---
    if has_target
        draw_frame(X_target_real, 1.5, 3, 'GOAL');
        draw_frame(X_start_real, 1.0, 1, 'Start');
        % 画一个半透明盒子表示起点基座区域
        draw_box(X_start_real, [0.5 0.3 0.1], [0.8 0.8 0.8], 0.2);
    end

    % 初始化视频写入
    if SAVE_VIDEO
        v = VideoWriter(MP4_FILENAME, 'MPEG-4');
        v.FrameRate = 1 / DELAY_TIME;
        open(v);
    end

    h_robot = []; h_base = []; h_traj = []; ee_path = [];
    
    fprintf('开始生成动画...\n');

    % ===========================================
    % 5. 逐帧循环
    % ===========================================
    for t = 1:Time
        % 清理上一帧的动态物体
        if ~isempty(h_robot), delete(h_robot); end
        if ~isempty(h_base), delete(h_base); end
        
        % 计算位置
        T_base_curr = eye(4);
        T_base_curr(1:3, 1:3) = R_basic_vals(:, :, t);
        T_base_curr(1:3, 4)   = p_basic_vals(:, t);
        
        q_curr = theta_traj(:, t);
        [joint_pts, ~] = calc_fk_exact(T_base_curr, T_base_offset, q_curr, DH);
        
        % 绘图: 基座 (蓝色盒子)
        h_base = draw_box(T_base_curr, [0.5 0.3 0.1], 'b', 0.3);
        
        % 绘图: 连杆 (加粗线条 + 关节球)
        h_robot_line = plot3(joint_pts(1,:), joint_pts(2,:), joint_pts(3,:), ...
            'b-', 'LineWidth', 4); % 连杆骨架
        h_robot_joints = plot3(joint_pts(1,:), joint_pts(2,:), joint_pts(3,:), ...
            'co', 'MarkerSize', 8, 'MarkerFaceColor', 'c'); % 关节球
        h_robot = [h_robot_line; h_robot_joints];
            
        % 绘图: 末端轨迹 (洋红色)
        ee_pos = joint_pts(:, end);
        ee_path = [ee_path, ee_pos];
        if ~isempty(h_traj), delete(h_traj); end
        h_traj = plot3(ee_path(1,:), ee_path(2,:), ee_path(3,:), 'm-', 'LineWidth', 2);
        
        % 更新标题
        if has_target
            err_pos = norm(ee_pos - X_target_real(1:3,4));
            title(sprintf('Frame: %d/%d | Error to Goal: %.2f m', t, Time, err_pos), 'FontSize', 14);
        else
            title(sprintf('Frame: %d/%d', t, Time), 'FontSize', 14);
        end
        
        drawnow;
        
        if SAVE_VIDEO
            % --- 捕捉并保存帧 ---
            frame = getframe(gcf);
            im = frame2im(frame);
            [imind, cm] = rgb2ind(im, 256);
            
            % 1. 写入 GIF
            if t == 1
                imwrite(imind, cm, GIF_FILENAME, 'gif', 'Loopcount', inf, 'DelayTime', DELAY_TIME);
            else
                imwrite(imind, cm, GIF_FILENAME, 'gif', 'WriteMode', 'append', 'DelayTime', DELAY_TIME);
            end
            
            % 2. 写入 MP4
            writeVideo(v, frame);
        end
        
        fprintf('已处理帧: %d / %d\n', t, Time);
    end
    
    if SAVE_VIDEO
        close(v);
        fprintf('动画保存完成:\n GIF: %s\n MP4: %s\n', GIF_FILENAME, MP4_FILENAME);
    end
end

% ================= 辅助函数 =================

function [pts, T_final] = calc_fk_exact(T_base, T_base_offset, q, DH)
    % 正运动学计算
    dof = length(q);
    pts = zeros(3, dof + 2);
    
    % Point 1: Base Origin
    pts(:, 1) = T_base(1:3, 4);
    
    % Point 2: First Joint (after Base Offset)
    T_curr = T_base * T_base_offset;
    pts(:, 2) = T_curr(1:3, 4);
    
    for k = 1:dof
        % Joint Rotation
        Act = [cos(q(k)) -sin(q(k)) 0 0; sin(q(k)) cos(q(k)) 0 0; 0 0 1 0; 0 0 0 1];
        % Link Transform
        T_static = dh_transform(DH.a(k), DH.alpha(k), DH.d(k), DH.theta(k));
        
        T_curr = T_curr * Act * T_static;
        pts(:, k+2) = T_curr(1:3, 4);
    end
    T_final = T_curr;
end

function T = dh_transform(a, alpha, d, theta)
    ct = cos(theta); st = sin(theta); ca = cos(alpha); sa = sin(alpha);
    T = [ct, -st*ca, st*sa, a*ct; st, ct*ca, -ct*sa, a*st; 0, sa, ca, d; 0, 0, 0, 1];
end

function h = draw_frame(T, len, wid, txt)
    p = T(1:3,4); R = T(1:3,1:3);
    quiver3(p(1),p(2),p(3), R(1,1),R(2,1),R(3,1), len, 'r', 'LineWidth', wid, 'MaxHeadSize', 0.4);
    hold on;
    quiver3(p(1),p(2),p(3), R(1,2),R(2,2),R(3,2), len, 'g', 'LineWidth', wid, 'MaxHeadSize', 0.4);
    quiver3(p(1),p(2),p(3), R(1,3),R(2,3),R(3,3), len, 'b', 'LineWidth', wid, 'MaxHeadSize', 0.4);
    h=[];
    if ~isempty(txt), text(p(1),p(2),p(3)+len*0.2, txt, 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k'); end
end

function draw_sphere(c, r, col, alpha)
    % 绘制球体
    [x, y, z] = sphere(30); % 增加网格密度使其更圆
    surf(x*r+c(1), y*r+c(2), z*r+c(3), 'FaceColor', col, 'FaceAlpha', alpha, 'EdgeColor', 'none');
end

function h = draw_box(T, dim, col, alpha)
    % 绘制立方体
    dx=dim(1)/2; dy=dim(2)/2; dz=dim(3)/2;
    V = [-dx -dy -dz; dx -dy -dz; dx dy -dz; -dx dy -dz; -dx -dy dz; dx -dy dz; dx dy dz; -dx dy dz];
    V = (T(1:3,1:3) * V' + T(1:3,4))';
    F = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    h = patch('Vertices', V, 'Faces', F, 'FaceColor', col, 'FaceAlpha', alpha);
end