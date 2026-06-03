function visualize_result(mat_filename, save_video, video_name)
    % visualize_result('log_smooth_result.mat', true, 'robot_trajectory.mp4')
    % 适配 Julia 输出的 Sphere 障碍物格式
    
    % 新增参数:
    %   save_video - 是否保存视频 (可选, 默认 false)
    %   video_name - 视频文件名 (可选, 默认 'robot_animation.mp4')
    
    clc; close all;
    
    % 解析输入参数
    if nargin < 1
        files = dir('log_smooth_result.mat');
        if isempty(files), files = dir('log_*.mat'); end
        if isempty(files), error('未找到 .mat 文件'); end
        [~,idx] = sort([files.datenum]);
        mat_filename = files(idx(end)).name;
    end
    
    if nargin < 2
        save_video = true; % 默认不保存视频
    end
    
    if nargin < 3
        video_name = 'robot_animation.mp4'; % 默认视频文件名
    end
    
    % ==============================================================================
    % 1. 加载数据
    % ==============================================================================
    fprintf('正在加载: %s ...\n', mat_filename);
    data = load(mat_filename);
    if isfield(data, 'log'), log = data.log; else, log = data; end
    
    % --- 比例尺还原 ---
    if isfield(log, 'S'), S = double(log.S); else, S = 0.1; end
    SCALE = 1.0 / S; 
    fprintf('缩放因子 S=%.2f -> 放大显示倍数 SCALE=%.2f\n', S, SCALE);

    dof = double(log.dof);
    Time = double(log.Time);
    
    % ==============================================================================
    % 2. 数据解析
    % ==============================================================================
    
    % 2.1 基座位置 [Time, 3]
    p_base_traj = log.p_basic * SCALE; 
    
    % 2.2 基座姿态 [Time, 3, 3]
    % Julia 输出通常是 [3, 3, Time] 或 [Time, 3, 3]，根据 size 自动判断
    sz_R = size(log.R_basic);
    if length(sz_R) == 3 && sz_R(1) == 3 && sz_R(2) == 3
        R_base_traj = permute(log.R_basic, [3, 1, 2]); % 调整为 [Time, 3, 3]
    else
        R_base_traj = log.R_basic; 
    end
    
    % 2.3 关节角
    c_data = log.c;
    s_data = log.s;
    theta_traj = atan2(s_data, c_data); 

    % 2.4 RRT 参考路径
    has_ref = isfield(log, 'rrt_ref');
    if has_ref
        rrt_pos = log.rrt_ref(:, 1:3) * SCALE;
    end

    % ==============================================================================
    % 3. 绘图环境设置
    % ==============================================================================
    % DH 参数 (对应 SpaceRobotPlanner3D 中的定义)
    DH.a = [0.6, 0.6, 0.5]; 
    DH.alpha = zeros(1, dof); 
    DH.d = zeros(1, dof); 
    DH.theta = zeros(1, dof);
    T_base_off = eye(4); 
    
    figure('Color', 'w', 'Position', [100, 100, 1200, 800]);
    hold on; grid on; axis equal; box on;
    xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
    view(135, 25); 
    
    % 自适应坐标轴
    all_pos = p_base_traj;
    if has_ref, all_pos = [all_pos; rrt_pos]; end
    min_xyz = min(all_pos) - 1.5;
    max_xyz = max(all_pos) + 1.5;
    axis([min_xyz(1) max_xyz(1) min_xyz(2) max_xyz(2) min_xyz(3) max_xyz(3)]);

    % ==============================================================================
    % 4. 绘制静态元素
    % ==============================================================================

    % --- 4.1 绘制障碍物 (Sphere) ---
    if isfield(log, 'obstacles')
        obs_data = log.obstacles;
        % Julia 导出的 struct array 可能表现为 struct 或 cell
        if isstruct(obs_data)
            num_obs = length(obs_data);
        elseif iscell(obs_data)
            num_obs = length(obs_data);
        else
            num_obs = 1; % 假设单个结构
        end
        
        fprintf('绘制 %d 个障碍物 (Sphere)...\n', num_obs);
        
        for i = 1:num_obs
            % 提取数据
            if isstruct(obs_data)
                if num_obs > 1, dat = obs_data(i); else, dat = obs_data; end
            elseif iscell(obs_data)
                dat = obs_data{i};
            else
                dat = obs_data;
            end
            
            % 获取 Scaled 数据并还原
            c_real = dat.center * SCALE;
            r_real = dat.radius * SCALE;
            
            % 绘图: 红色半透明球体
            draw_sphere(c_real, r_real, [0.9 0.3 0.3], 0.4);
            text(c_real(1), c_real(2), c_real(3)+r_real+0.2, sprintf('Obs%d', i), ...
                'Color', 'r', 'FontSize', 10, 'HorizontalAlignment', 'center');
        end
    end

    % --- 4.2 绘制 RRT 参考路径 ---
    if has_ref
        plot3(rrt_pos(:,1), rrt_pos(:,2), rrt_pos(:,3), '--', ...
            'Color', [0.6 0 0.8], 'LineWidth', 1.5, 'DisplayName', 'RRT Reference');
        plot3(rrt_pos(:,1), rrt_pos(:,2), rrt_pos(:,3), '.', ...
            'Color', [0.6 0 0.8], 'MarkerSize', 8, 'DisplayName', 'RRT Waypoints');
    end

    % --- 4.3 绘制 SOS 优化路径 ---
    plot3(p_base_traj(:,1), p_base_traj(:,2), p_base_traj(:,3), '-', ...
        'Color', [0 0.7 0.9], 'LineWidth', 2, 'DisplayName', 'SOS Smooth Path');
    
    legend('show', 'Location', 'northeast');

    % ==============================================================================
    % 5. 动画循环
    % ==============================================================================
    h_robot = []; h_base = []; h_traj_ee = []; 
    ee_path_hist = [];
    
    % --- 5.1 初始化视频写入器 ---
    if save_video
        try
            % 创建视频写入对象 (支持 MP4 格式)
            v = VideoWriter(video_name, 'MPEG-4');
            % 设置帧率 (与动画循环中的 pause 时间匹配)
            v.FrameRate = 20; % 20 FPS
            % 设置视频质量 (0-100, 100为最高质量)
            v.Quality = 95;
            % 打开视频文件准备写入
            open(v);
            fprintf('正在录制视频: %s (帧率: %d FPS)...\n', video_name, v.FrameRate);
        catch ME
            warning('视频创建失败: %s\n将仅显示动画而不保存视频。', ME.message);
            save_video = false;
        end
    end
    
    fprintf('按任意键开始动画...\n');
    % pause; % 如果不想自动开始，取消注释此行
    pause(0.5);
    
    for t = 1:Time
        if ~isempty(h_robot), delete(h_robot); end
        if ~isempty(h_base), delete(h_base); end
        
        % 当前状态
        R_curr = squeeze(R_base_traj(t, :, :));
        p_curr = p_base_traj(t, :)';
        q_curr = theta_traj(t, :);
        
        % 构建变换矩阵
        T_b = eye(4);
        T_b(1:3, 1:3) = R_curr;
        T_b(1:3, 4)   = p_curr;
        
        % 计算 FK
        [pts, ~] = calc_fk(T_b, T_base_off, q_curr, DH);
        
        % --- 绘图 ---
        % 1. 基座 (蓝色盒子)
        h_base = draw_box_center(T_b, [0.5 0.4 0.3], [0.3 0.4 0.8], 0.6);
        
        % 2. 机械臂 (黑色连杆 + 关节点)
        h_robot = plot3(pts(1,:), pts(2,:), pts(3,:), 'k-o', ...
            'LineWidth', 2.5, 'MarkerFaceColor', 'w', 'MarkerSize', 5);
        
        % 3. 末端轨迹 (粉色实线)
        ee_pos = pts(:, end);
        ee_path_hist = [ee_path_hist, ee_pos];
        if ~isempty(h_traj_ee), delete(h_traj_ee); end
        h_traj_ee = plot3(ee_path_hist(1,:), ee_path_hist(2,:), ee_path_hist(3,:), ...
            'm-', 'LineWidth', 1.5);
        
        title(sprintf('Time Step: %d / %d', t, Time));
        drawnow;
        
        % --- 5.2 捕获帧并写入视频 ---
        if save_video && exist('v', 'var')
            try
                % 捕获当前帧
                frame = getframe(gcf);
                % 写入视频帧
                writeVideo(v, frame);
            catch ME
                warning('视频帧写入失败: %s', ME.message);
                save_video = false;
            end
        end
        
        % 帧率控制
        pause(0.05);
    end
    
    % --- 5.3 关闭视频文件 ---
    if save_video && exist('v', 'var') && isvalid(v)
        try
            close(v);
            fprintf('视频保存成功: %s\n', video_name);
        catch ME
            warning('视频关闭失败: %s', ME.message);
        end
    end
    
    fprintf('动画结束.\n');
end

% ==============================================================================
% 辅助函数 (保持不变)
% ==============================================================================

function [pts, T_final] = calc_fk(T_base, T_off, q, DH)
    % 标准 DH 正运动学
    pts = zeros(3, length(q)+2);
    pts(:,1) = T_base(1:3,4); % 基座中心
    
    T = T_base * T_off;
    pts(:,2) = T(1:3,4);      % 臂基座
    
    for k=1:length(q)
        ct=cos(DH.theta(k)); st=sin(DH.theta(k)); ca=cos(DH.alpha(k)); sa=sin(DH.alpha(k));
        
        % 关节转动
        Act = [cos(q(k)) -sin(q(k)) 0 0; sin(q(k)) cos(q(k)) 0 0; 0 0 1 0; 0 0 0 1];
        
        % 连杆变换 (Standard DH)
        T_dh = [ct -st*ca st*sa DH.a(k)*ct;
                st  ct*ca -ct*sa DH.a(k)*st;
                0   sa    ca    DH.d(k);
                0   0     0     1];
            
        T = T * Act * T_dh;
        pts(:,k+2) = T(1:3,4);
    end
    T_final = T;
end

function draw_sphere(c, r, col, a)
    [x,y,z] = sphere(30);
    surf(x*r+c(1), y*r+c(2), z*r+c(3), ...
        'FaceColor', col, 'FaceAlpha', a, 'EdgeColor', 'none', 'FaceLighting', 'gouraud');
    light('Position',[0 0 10], 'Style', 'local');
    material shiny;
end

function h = draw_box_center(T, dim, col, alpha)
    % 绘制以 T 为中心的 Box
    dx=dim(1)/2; dy=dim(2)/2; dz=dim(3)/2;
    V=[-dx -dy -dz; dx -dy -dz; dx dy -dz; -dx dy -dz; ...
       -dx -dy  dz; dx -dy  dz; dx dy  dz; -dx dy  dz];
   
    % 变换
    V = (T(1:3,1:3) * V' + T(1:3,4))';
    
    F=[1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    h = patch('Vertices',V,'Faces',F,'FaceColor',col,'FaceAlpha',alpha, 'EdgeColor', 'k');
end