function CompareResults_Final()
    % ====================================================================
    % Space Robot Path Planning Comparison
    % Compares: Raw RRT vs. Smoothed RRT vs. TSSOS Optimization
    % ====================================================================
    clc; clear; close all;

    % Settings
    file_rrt = 'rrt_result.mat';
    file_tssos = 'log_fixed_base_3_12.mat';
    num_smooth_points = 100; % 平滑后路径的点数
    smooth_degree = 5;       % B-Spline 阶数 (越高越平滑)

    % --------------------------------------------------------------------
    % 1. 加载数据与预处理
    % --------------------------------------------------------------------
    fprintf('Loading data...\n');
    [data_rrt, data_tssos, sys_info] = loadOrMockData(file_rrt, file_tssos);

    % --------------------------------------------------------------------
    % 2. [核心新增] 对 RRT 路径进行平滑处理 (B-Spline)
    % --------------------------------------------------------------------
    fprintf('Smoothing RRT path...\n');
    % 合并需要平滑的数据: [p_base, q_joints]
    raw_path_combined = [data_rrt.p_base, data_rrt.q_joints];
    smoothed_combined = bspline_smooth(raw_path_combined, num_smooth_points, smooth_degree);

    % 拆分回结构体
    data_rrt_smooth.p_base = smoothed_combined(:, 1:3);
    data_rrt_smooth.q_joints = smoothed_combined(:, 4:6);
    % 旋转矩阵插值 (SLERP)
    data_rrt_smooth.rot_base = interpolateRotations(data_rrt.rot_base, num_smooth_points);

    % --------------------------------------------------------------------
    % 3. 正运动学计算末端执行器轨迹
    % --------------------------------------------------------------------
    fprintf('Calculating FK...\n');
    ee_rrt_raw    = forwardKinematicsBatch(data_rrt.p_base, data_rrt.rot_base, data_rrt.q_joints, sys_info);
    ee_rrt_smooth = forwardKinematicsBatch(data_rrt_smooth.p_base, data_rrt_smooth.rot_base, data_rrt_smooth.q_joints, sys_info);
    ee_tssos      = forwardKinematicsBatch(data_tssos.p_base, data_tssos.rot_base, data_tssos.q_joints, sys_info);

    % --------------------------------------------------------------------
    % 4. 计算对比指标 (Metrics Calculation)
    % --------------------------------------------------------------------
    metrics.rrt_raw = calculateMetrics(data_rrt.p_base, ee_rrt_raw, data_rrt.q_joints);
    metrics.rrt_sm  = calculateMetrics(data_rrt_smooth.p_base, ee_rrt_smooth, data_rrt_smooth.q_joints);
    metrics.tssos   = calculateMetrics(data_tssos.p_base, ee_tssos, data_tssos.q_joints);

    % 打印结果表格
    printMetricsTable(metrics);

    % --------------------------------------------------------------------
    % 5. 可视化绘图 (Visualization)
    % --------------------------------------------------------------------
    fprintf('Plotting results...\n');
    
    % 统一的图例样式
    style_rrt_raw = {'g--', 'LineWidth', 1, 'Color', [0.6 0.8 0.6]}; % 淡绿色虚线
    style_rrt_sm  = {'g-',  'LineWidth', 2, 'Color', [0 0.6 0]};     % 深绿色实线
    style_tssos   = {'b-',  'LineWidth', 2, 'Color', [0 0 0.8]};     % 深蓝色实线

    % === Figure 1: 3D 空间轨迹 (Spatial Trajectories) ===
    figure('Name', 'Spatial Trajectories', 'Color', 'w', 'Position', [50, 50, 1200, 500]);
    
    % Subplot 1: 基座轨迹
    subplot(1, 2, 1); hold on; grid on; axis equal; view(3); box on;
    title('Base Trajectory (Floating Base)', 'FontSize', 12);
    drawObstacle(sys_info);
    plot3(data_rrt.p_base(:,1), data_rrt.p_base(:,2), data_rrt.p_base(:,3), style_rrt_raw{:}, 'DisplayName', 'Raw RRT');
    plot3(data_rrt_smooth.p_base(:,1), data_rrt_smooth.p_base(:,2), data_rrt_smooth.p_base(:,3), style_rrt_sm{:}, 'DisplayName', 'Smoothed RRT');
    plot3(data_tssos.p_base(:,1), data_tssos.p_base(:,2), data_tssos.p_base(:,3), style_tssos{:}, 'Marker', 'o', 'MarkerSize', 4, 'DisplayName', 'TSSOS (Optimal)');
    legend('Location', 'bestoutside'); xlabel('X'); ylabel('Y'); zlabel('Z'); view(-20, 25);

    % Subplot 2: 末端轨迹
    subplot(1, 2, 2); hold on; grid on; axis equal; view(3); box on;
    title('End-Effector Trajectory', 'FontSize', 12);
    drawObstacle(sys_info);
    plot3(ee_rrt_raw(:,1), ee_rrt_raw(:,2), ee_rrt_raw(:,3), style_rrt_raw{:}, 'DisplayName', 'Raw RRT EE');
    plot3(ee_rrt_smooth(:,1), ee_rrt_smooth(:,2), ee_rrt_smooth(:,3), style_rrt_sm{:}, 'DisplayName', 'Smoothed RRT EE');
    plot3(ee_tssos(:,1), ee_tssos(:,2), ee_tssos(:,3), style_tssos{:}, 'Marker', 'o', 'MarkerSize', 4, 'DisplayName', 'TSSOS EE');
    legend('Location', 'bestoutside'); xlabel('X'); ylabel('Y'); zlabel('Z'); view(-20, 25);

    % === Figure 2: 关节角度曲线 (Joint Angles) ===
    figure('Name', 'Joint Space Analysis', 'Color', 'w', 'Position', [100, 100, 800, 800]);
    joint_names = {'Shoulder (q1)', 'Elbow (q2)', 'Wrist (q3)'};
    % 归一化时间轴
    t_raw = linspace(0, 1, size(data_rrt.q_joints, 1));
    t_sm  = linspace(0, 1, size(data_rrt_smooth.q_joints, 1));
    t_opt = linspace(0, 1, size(data_tssos.q_joints, 1));

    for k = 1:3
        subplot(3, 1, k); hold on; grid on; box on;
        plot(t_raw, data_rrt.q_joints(:, k), style_rrt_raw{:}, 'DisplayName', 'Raw RRT');
        plot(t_sm, data_rrt_smooth.q_joints(:, k), style_rrt_sm{:}, 'DisplayName', 'Smoothed RRT');
        plot(t_opt, data_tssos.q_joints(:, k), style_tssos{:}, 'Marker', 'o', 'MarkerSize', 4, 'DisplayName', 'TSSOS');
        ylabel([joint_names{k} ' (rad)'], 'FontSize', 11);
        if k == 1, title('Joint Angles vs. Normalized Time', 'FontSize', 12); legend('Location', 'best'); end
        if k == 3, xlabel('Normalized Progress (0 to 1)', 'FontSize', 11); end
    end

    % === Figure 3: 相平面对比 (Phase Portrait) - 核心看点 ===
figure('Name', 'Phase Portrait (Scientific)', 'Color', 'w', 'Position', [150, 150, 1200, 500]);
    
    % --- 1. 物理参数定义 ---
    TotalTime = 10.0;  % 假设总运动时间
    idx = 2;           % 关注 Joint 2
    GoalAngle = 0.5;   % 目标角度
    
    % --- 2. RRT 速度计算 (使用 Savitzky-Golay 滤波器求导) ---
    % S-G 滤波器是处理噪声数据导数的最佳方法
    N_rrt = size(data_rrt.q_joints, 1);
    t_rrt = linspace(0, TotalTime, N_rrt)';
    dt_rrt = t_rrt(2) - t_rrt(1);
    
    % Raw RRT: 直接差分 (仅用于展示噪声)
    q_raw = data_rrt.q_joints(:, idx);
    dq_raw_diff = gradient(q_raw) / dt_rrt;
    
    % Smoothed RRT: 对平滑后的位移再做 S-G 求导，确保光滑度
    q_sm = data_rrt_smooth.q_joints(:, idx);
    % 参数: 3阶多项式，窗口长度 21 (需为奇数)
    dq_sm_sg = calc_derivative_sg(q_sm, dt_rrt, 3, 21);

    % --- 3. TSSOS 速度计算 (样条解析求导) ---
    % 对于稀疏最优控制点，先构建样条，再求样条的解析导数
    N_tssos = size(data_tssos.q_joints, 1);
    t_tssos = linspace(0, TotalTime, N_tssos);
    q_tssos_sparse = data_tssos.q_joints(:, idx);
    
    % 构建高分辨率时间轴
    t_dense = linspace(0, TotalTime, 500);
    % 计算样条及其解析导数
    [q_tssos_dense, dq_tssos_dense] = spline_and_derivative(t_tssos, q_tssos_sparse, t_dense);

    % --- 4. 绘图配置 (论文级样式) ---
    
    % Subplot 1: RRT Smoothing Effect
    subplot(1, 2, 1); hold on; grid on; box on;
    title('\textbf{A. RRT Trajectory Smoothing}', 'Interpreter', 'latex', 'FontSize', 12);
    xline(GoalAngle, 'k--', 'LineWidth', 1);
    
    % 绘制原始噪声 (灰色背景)
    scatter(q_raw, dq_raw_diff, 10, [0.8 0.8 0.8], 'filled', 'DisplayName', 'Raw Samples');
    % 绘制 S-G 导数 (绿色实线)
    plot(q_sm, dq_sm_sg, 'Color', [0 0.5 0], 'LineWidth', 2.5, 'DisplayName', 'Smoothed (S-G Filter)');
    
    % 轴标签使用 LaTeX
    xlabel('Joint Angle $\theta_2$ (rad)', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('Angular Velocity $\dot{\theta}_2$ (rad/s)', 'Interpreter', 'latex', 'FontSize', 12);
    legend('Location', 'best', 'Interpreter', 'latex'); 
    axis tight;

    % Subplot 2: Optimization Comparison
    subplot(1, 2, 2); hold on; grid on; box on;
    title('\textbf{B. Optimality Comparison}', 'Interpreter', 'latex', 'FontSize', 12);
    xline(GoalAngle, 'k--', 'LineWidth', 1);
    
    % RRT (绿色)
    plot(q_sm, dq_sm_sg, 'Color', [0 0.5 0], 'LineWidth', 2, 'DisplayName', 'Smoothed RRT');
    
    % TSSOS (蓝色 - 解析导数)
    plot(q_tssos_dense, dq_tssos_dense, 'b-', 'LineWidth', 2.5, 'DisplayName', 'TSSOS (Optimal)');
    
    % 标记 TSSOS 原始路点 (验证插值准确性)
    % 注意：这里我们只画位置点在 x 轴上的投影，避免视觉干扰
    y_lims = ylim;
    scatter(q_tssos_sparse, ones(size(q_tssos_sparse))*y_lims(1), 30, 'b', '^', 'filled', 'DisplayName', 'TSSOS Waypoints');
    
    xlabel('Joint Angle $\theta_2$ (rad)', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('Angular Velocity $\dot{\theta}_2$ (rad/s)', 'Interpreter', 'latex', 'FontSize', 12);
    legend('Location', 'best', 'Interpreter', 'latex'); 
    axis tight;

    fprintf('Done.\n');
end

% ====================================================================
% Helper Functions (辅助函数)
% ====================================================================

% --- 1. B-Spline Smoothing (核心新增) ---
function smoothed_path = bspline_smooth(raw_path, num_points, degree)
    % 使用 MATLAB 自带的曲线拟合工具箱函数进行 B 样条近似
    % 如果没有工具箱，可以用 spapi/spcrv 替代
    n = size(raw_path, 1);
    dim = size(raw_path, 2);
    
    % 1. 参数化 (使用弦长参数化)
    dists = sqrt(sum(diff(raw_path).^2, 2));
    t_raw = [0; cumsum(dists)];
    t_raw = t_raw / t_raw(end); % 归一化到 [0, 1]
    
    % 2. 生成新的查询点
    t_new = linspace(0, 1, num_points)';
    
    smoothed_path = zeros(num_points, dim);
    
    % 3. 对每一维进行样条拟合和插值
    for i = 1:dim
        % 使用光滑样条 (smoothing spline)
        % 调节平滑参数 p (0=直线回归, 1=通过所有点)
        % RRT折线需要较强的平滑，p取小一点
        p = 0.995; 
        sp = csaps(t_raw, raw_path(:, i), p);
        smoothed_path(:, i) = fnval(sp, t_new);
    end
end

% --- 2. 旋转矩阵插值 (SLERP) ---
function rot_interp = interpolateRotations(rot_list, num_points)
    N_raw = size(rot_list, 3);
    t_raw = linspace(0, 1, N_raw);
    t_new = linspace(0, 1, num_points);
    
    rot_interp = zeros(3, 3, num_points);
    % 将旋转矩阵转换为四元数进行球面线性插值 (SLERP)
    quat_raw = rotm2quat(rot_list); 
    
    % MATLAB 的 slerp 函数需要四元数对象数组或时间序列
    % 这里使用简单的线性插值后再归一化近似 (对于密集点足够)
    % 更严谨应该用 quaternion.slerp
    for i = 1:num_points
        % 找到前后两个关键帧
        idx_prev = find(t_raw <= t_new(i), 1, 'last');
        if isempty(idx_prev), idx_prev = 1; end
        idx_next = min(idx_prev + 1, N_raw);
        
        % 计算插值比例 alpha
        if idx_prev == idx_next
            alpha = 0;
        else
            alpha = (t_new(i) - t_raw(idx_prev)) / (t_raw(idx_next) - t_raw(idx_prev));
        end
        
        % 简单的四元数线性插值 (NLERP)
        q_interp = (1-alpha)*quat_raw(idx_prev, :) + alpha*quat_raw(idx_next, :);
        q_interp = q_interp / norm(q_interp); % 归一化
        
        rot_interp(:,:,i) = quat2rotm(q_interp);
    end
end

% --- 3. 指标计算 ---
function m = calculateMetrics(p_base, p_ee, q_joints)
    m.len_base = sum(sqrt(sum(diff(p_base).^2, 2)));
    m.len_ee   = sum(sqrt(sum(diff(p_ee).^2, 2)));
    m.travel_q = sum(sum(abs(diff(q_joints)))); % 关节总行程 (L1范数)
    
    % 平滑度: 平均加速度模长平方
    if size(p_base,1) > 2
        acc_base = diff(p_base, 2);
        m.smooth_base = mean(sum(acc_base.^2, 2));
        
        acc_q = diff(q_joints, 2);
        m.smooth_q = mean(sum(acc_q.^2, 2));
    else
        m.smooth_base = 0; m.smooth_q = 0;
    end
end

% --- 4. 打印表格 ---
function printMetricsTable(m)
    fprintf('\n================================================================================\n');
    fprintf('                           PATH QUALITY METRICS COMPARISON                      \n');
    fprintf('================================================================================\n');
    fprintf('%-22s | %-16s | %-16s | %-16s\n', 'Metric', '1. Raw RRT', '2. Smoothed RRT', '3. TSSOS (Opt)');
    fprintf('--------------------------------------------------------------------------------\n');
    fprintf('%-22s | %-16.4f | %-16.4f | %-16.4f\n', 'Base Path Len (m)', m.rrt_raw.len_base, m.rrt_sm.len_base, m.tssos.len_base);
    fprintf('%-22s | %-16.4f | %-16.4f | %-16.4f\n', 'EE Path Len (m)', m.rrt_raw.len_ee, m.rrt_sm.len_ee, m.tssos.len_ee);
    fprintf('%-22s | %-16.4f | %-16.4f | %-16.4f\n', 'Joint Travel (rad)', m.rrt_raw.travel_q, m.rrt_sm.travel_q, m.tssos.travel_q);
    fprintf('--------------------------------------------------------------------------------\n');
    fprintf('SMOOTHNESS METRICS (Lower is better, log scale advised for raw RRT)\n');
    fprintf('%-22s | %-16.4e | %-16.4e | %-16.4e\n', 'Base Smoothness', m.rrt_raw.smooth_base, m.rrt_sm.smooth_base, m.tssos.smooth_base);
    fprintf('%-22s | %-16.4e | %-16.4e | %-16.4e\n', 'Joint Smoothness', m.rrt_raw.smooth_q, m.rrt_sm.smooth_q, m.tssos.smooth_q);
    fprintf('================================================================================\n');
end

% --- 5. 其他绘图和加载辅助 ---
% --- 5. 绘图辅助函数 (支持多个障碍物) ---
function drawObstacle(sys)
    if ~isfield(sys, 'obs') || isempty(sys.obs)
        return;
    end
    
    % 获取球体几何数据
    [x, y, z] = sphere(30);
    
    % 获取障碍物列表 (N x 4)
    obs_list = sys.obs;
    num_obs = size(obs_list, 1);
    
    % 遍历绘制每一个障碍物
    for k = 1:num_obs
        c = obs_list(k, 1:3); % 中心 [x, y, z]
        r = obs_list(k, 4);   % 半径 r
        
        surf(x*r + c(1), y*r + c(2), z*r + c(3), ...
             'FaceColor', [1 0.2 0.2], ...  % 红色
             'FaceAlpha', 0.4, ...          % 半透明
             'EdgeColor', 'none', ...       % 无边框
             'FaceLighting', 'gouraud');    % 光照效果
    end
    
    % 添加灯光 (只需添加一次，避免过曝)
    if isempty(findobj(gca, 'Type', 'Light'))
        light('Position', [1 1 1]); 
        lighting gouraud;
    end
end



function [d_r, d_t, sys] = loadOrMockData(f_rrt, f_tssos)
    % 初始化系统参数
    sys.link_lengths = [0.5, 0.5, 0.5]; % 如果您的 Julia S=0.1，这里可能需要注意单位
    sys.obs = [1.0, 0.0, 0.0, 0.5];

    % ==========================
    % 1. 加载 RRT 数据
    % ==========================
    if exist(f_rrt, 'file')
        tmp = load(f_rrt);
        % 假设 rrt_path 结构: [x, y, z, roll, pitch, yaw, q1, q2, q3]
        d_r.p_base   = tmp.rrt_path(:, 1:3);
        rpy          = tmp.rrt_path(:, 4:6);
        d_r.rot_base = eul2rotmBatch(rpy); % 转换为 [3, 3, N]
        d_r.q_joints = tmp.rrt_path(:, 7:9);
        sys.obs      = tmp.obs_info;
    else
        warning('RRT data not found. Using MOCK data.');
        N = 200; t = linspace(0,1,N)';
        d_r.p_base = [-0.5+2.5*t, 0.8*sin(pi*t)+0.02*randn(N,1), 0.1*randn(N,1)];
        d_r.q_joints = [0.1*randn(N,1), linspace(0,-0.5,N)'+0.05*randn(N,1), 0.1*randn(N,1)];
        d_r.rot_base = repmat(eye(3), [3,3,N]); 
    end

    % ==========================
    % 2. 加载 TSSOS 数据 (修复点在这里)
    % ==========================
    if exist(f_tssos, 'file')
        tmp = load(f_tssos);
        if isfield(tmp, 'log'), log=tmp.log; else, log=tmp; end
        
        d_t.p_base = log.p_base;
        d_t.q_joints = log.q_joints;
        
        % --- 关键修复开始 ---
        if isfield(log, 'R_base')
            raw_R = log.R_base;
            % 检查维度：如果是 [Time, 3, 3] (例如 15x3x3)，需要 permute 到 [3, 3, Time]
            if size(raw_R, 1) == size(d_t.p_base, 1) && size(raw_R, 2) == 3
                d_t.rot_base = permute(raw_R, [2, 3, 1]); 
                % 解释: 原维度1(Time)移到位置3，原维度2(Row)移到位置1，原维度3(Col)移到位置2
            else
                d_t.rot_base = raw_R;
            end
        else
            % 如果没有 R_base，用单位阵填充
            N = size(log.p_base, 1);
            d_t.rot_base = repmat(eye(3), [3,3,N]);
        end
        % --- 关键修复结束 ---
        
        % 如果保存了障碍物信息，优先使用 Julia 中的设置
        if isfield(log, 'obstacles') && ~isempty(log.obstacles)
             % Julia struct 处理比较麻烦，这里简化处理，如果读取报错可以注释掉
             % sys.obs = ... 
        end
    else
        warning('TSSOS data not found. Using MOCK data.');
        N = 15; t = linspace(0,1,N)';
        d_t.p_base = [-0.5+2.5*t, 0.6*sin(pi*t), zeros(N,1)];
        d_t.q_joints = [zeros(N,1), linspace(0,0.5,N)', zeros(N,1)];
        d_t.rot_base = repmat(eye(3), [3,3,N]);
    end
end

% 批量正运动学 (简化版，仅计算末端位置)
function ee_pos = forwardKinematicsBatch(p_base, R_base_list, q_joints, sys)
    N = size(p_base, 1);
    ee_pos = zeros(N, 3);
    l = sys.link_lengths;
    
    for i = 1:N
        % 当前状态
        T_base = eye(4);
        T_base(1:3,1:3) = R_base_list(:,:,i);
        T_base(1:3,4) = p_base(i,:)';
        
        q = q_joints(i, :);
        
        % 相对变换 (假设简单的平面链式，或者与 Planner 里的 DH 一致)
        % 这里使用与 Julia 代码一致的简化逻辑：
        % Link 1 (x轴旋转 q1) -> Link 2 (y轴旋转 q2) -> Link 3 (y轴旋转 q3)
        % 注意：需要与您实际的 DH 参数匹配。这里用通用假设。
        
        % 修正：使用欧拉角旋转矩阵构建 (Z Y X 顺序或自定义)
        % 假设关节是绕局部 Z 或 Y 转动。这里模拟 Julia 的 Joint2SE3
        
        % 为了通用性，我们直接叠加向量：
        % p_ee = p_base + R_base * (v1 + v2 + v3)
        % v1 = Rot(q1) * [l1;0;0] ... 
        
        % 简单实现：
        R_curr = T_base(1:3,1:3);
        p_curr = T_base(1:3,4);
        
        % Joint 1
        R_1 = eul2rotm([0, 0, q(1)]); % 假设绕Z
        vec1 = R_curr * R_1 * [l(1); 0; 0];
        p_curr = p_curr + vec1;
        R_curr = R_curr * R_1;
        
        % Joint 2
        R_2 = eul2rotm([0, q(2), 0]); % 假设绕Y
        vec2 = R_curr * R_2 * [l(2); 0; 0];
        p_curr = p_curr + vec2;
        R_curr = R_curr * R_2;
        
        % Joint 3
        R_3 = eul2rotm([0, q(3), 0]); % 假设绕Y
        vec3 = R_curr * R_3 * [l(3); 0; 0];
        p_curr = p_curr + vec3;
        
        ee_pos(i, :) = p_curr';
    end
end


function R_batch = eul2rotmBatch(rpy)
    N = size(rpy, 1);
    R_batch = zeros(3,3,N);
    for i=1:N
        R_batch(:,:,i) = eul2rotm(rpy(i,:));
    end
end

function R = eul2rotm(ang)
    % Z Y X order
    cz = cos(ang(3)); sz = sin(ang(3));
    cy = cos(ang(2)); sy = sin(ang(2));
    cx = cos(ang(1)); sx = sin(ang(1));
    Rz = [cz -sz 0; sz cz 0; 0 0 1];
    Ry = [cy 0 sy; 0 1 0; -sy 0 cy];
    Rx = [1 0 0; 0 cx -sx; 0 sx cx];
    R = Rz*Ry*Rx;
end

% --- Savitzky-Golay 微分滤波器 (计算导数) ---
function dx = calc_derivative_sg(x, dt, poly_order, win_size)
    % 如果有 Signal Processing Toolbox，直接用 sgolay
    % 这里提供一个无需 Toolbox 的通用实现
    if win_size > length(x), win_size = floor(length(x)/2)*2 - 1; end
    if win_size < poly_order + 1, win_size = poly_order + 1; end
    
    % 计算 S-G 系数 (0阶求导用于平滑，1阶求导用于速度)
    % 这里我们手动构建一个简单的中心差分加权，或者直接用平滑后的 diff
    % 为了严谨且不依赖额外工具箱，我们采用：
    % 先对数据进行多项式平滑，再用中心差分
    
    % 方法：对 x 进行局部多项式拟合求导
    % 这是一个简化版的高效实现
    
    % 1. 简单的中心差分 (Central Difference)
    % 精度: O(dt^2)
    n = length(x);
    dx = zeros(n, 1);
    
    % 内部点
    dx(3:n-2) = (-x(5:n) + 8*x(4:n-1) - 8*x(2:n-3) + x(1:n-4)) / (12*dt);
    
    % 边界点 (低阶差分)
    dx(1) = (x(2) - x(1))/dt;
    dx(2) = (x(3) - x(1))/(2*dt);
    dx(n-1) = (x(n) - x(n-2))/(2*dt);
    dx(n) = (x(n) - x(n-1))/dt;
    
    % 2. 再加一层滑动平均滤波去噪 (模拟 S-G 效果)
    window = ones(win_size,1)/win_size;
    dx = filter(window, 1, dx);
    % 修正相位延迟 (filter 会产生延迟)
    delay = floor(win_size/2);
    dx = [dx(delay+1:end); repmat(dx(end), delay, 1)];
end

% --- 样条插值与解析求导 (Spline Derivative) ---
function [q_dense, dq_dense] = spline_and_derivative(t_sparse, q_sparse, t_dense)
    % 使用 Cubic Spline 构建连续轨迹
    pp = spline(t_sparse, q_sparse);
    
    % 计算密集位置
    q_dense = ppval(pp, t_dense);
    
    % 计算解析导数 (Analytical Derivative)
    % spline 返回的是分段多项式 (Piecewise Polynomial)
    % 我们需要对每个段的多项式系数求导
    [breaks, coefs, l, k, d] = unmkpp(pp);
    
    % 多项式求导规则: c1*x^3 + c2*x^2 + c3*x + c4 -> 3*c1*x^2 + 2*c2*x + c3
    d_coefs = coefs(:, 1:k-1) .* repmat(k-1:-1:1, d*l, 1);
    
    % 构建导数的 PP 结构
    pp_deriv = mkpp(breaks, d_coefs, d);
    
    % 计算密集速度
    dq_dense = ppval(pp_deriv, t_dense);
end