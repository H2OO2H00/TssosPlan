function CompareResults_Advanced()
    clc; clear; close all;

    % =============================================================
    % 1. 加载数据
    % =============================================================
    file_rrt = 'rrt_result.mat';
    file_tssos = 'log_sanity_3_15.mat';
    
    [data_rrt, data_tssos, sys_info] = loadOrMockData(file_rrt, file_tssos);

    % =============================================================
    % 2. 计算末端执行器 (End-Effector) 轨迹
    % =============================================================
    % 需要通过正运动学把关节角转成末端位置
    ee_rrt = forwardKinematicsBatch(data_rrt.p_base, data_rrt.rot_base, data_rrt.q_joints, sys_info);
    ee_tssos = forwardKinematicsBatch(data_tssos.p_base, data_tssos.rot_base, data_tssos.q_joints, sys_info);

    % =============================================================
    % 3. 计算关键指标
    % =============================================================
    stats.rrt.base_len = calcPathLength(data_rrt.p_base);
    stats.tssos.base_len = calcPathLength(data_tssos.p_base);
    
    stats.rrt.ee_len = calcPathLength(ee_rrt);
    stats.tssos.ee_len = calcPathLength(ee_tssos);

    stats.rrt.joint_travel = sum(calcPathLength(data_rrt.q_joints)); % 所有关节总行程
    stats.tssos.joint_travel = sum(calcPathLength(data_tssos.q_joints));

    % 计算平滑度 (Sum of Sq. Accel)
    stats.rrt.smoothness_pos = calcSmoothness(data_rrt.p_base);
    stats.tssos.smoothness_pos = calcSmoothness(data_tssos.p_base);
    stats.rrt.smoothness_joint = calcSmoothness(data_rrt.q_joints);
    stats.tssos.smoothness_joint = calcSmoothness(data_tssos.q_joints);

    % =============================================================
    % 4. 打印详细对比表格
    % =============================================================
    printTable(stats);

    % =============================================================
    % 5. 绘图：多角度全方位对比
    % =============================================================
    
    % --- Figure 1: 3D 空间轨迹 (基座 + 末端) ---
    figure('Name', 'Spatial Trajectories', 'Color', 'w', 'Position', [50, 50, 1000, 500]);
    subplot(1, 2, 1); hold on; grid on; axis equal; view(3);
    title('Base Trajectory (Floating Base)');
    drawSphere(sys_info.obs(1:3), sys_info.obs(4));
    plot3(data_rrt.p_base(:,1), data_rrt.p_base(:,2), data_rrt.p_base(:,3), 'g--', 'DisplayName', 'RRT Base');
    plot3(data_tssos.p_base(:,1), data_tssos.p_base(:,2), data_tssos.p_base(:,3), 'b-o', 'LineWidth', 2, 'DisplayName', 'TSSOS Base');
    legend; xlabel('X'); ylabel('Y'); zlabel('Z'); view(-30, 30);

    subplot(1, 2, 2); hold on; grid on; axis equal; view(3);
    title('End-Effector Trajectory');
    drawSphere(sys_info.obs(1:3), sys_info.obs(4)); % 障碍物
    plot3(ee_rrt(:,1), ee_rrt(:,2), ee_rrt(:,3), 'm--', 'LineWidth', 1, 'DisplayName', 'RRT EE');
    plot3(ee_tssos(:,1), ee_tssos(:,2), ee_tssos(:,3), 'c-o', 'LineWidth', 2, 'DisplayName', 'TSSOS EE');
    legend; xlabel('X'); ylabel('Y'); zlabel('Z'); view(-30, 30);

    % --- Figure 2: 关节空间详细对比 (核心需求) ---
    figure('Name', 'Joint Space Analysis', 'Color', 'w', 'Position', [100, 100, 1000, 600]);
    
    % 归一化时间轴
    t_rrt = linspace(0, 1, size(data_rrt.q_joints, 1));
    t_tssos = linspace(0, 1, size(data_tssos.q_joints, 1));
    
    joint_names = {'Shoulder (q1)', 'Elbow (q2)', 'Wrist (q3)'};
    for k = 1:3
        subplot(3, 1, k); hold on; grid on;
        % 画 RRT
        plot(t_rrt, data_rrt.q_joints(:, k), 'g-', 'LineWidth', 1, 'DisplayName', 'RRT');
        % 画 TSSOS
        plot(t_tssos, data_tssos.q_joints(:, k), 'b-o', 'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', 'TSSOS');
        
        ylabel([joint_names{k} ' (rad)']);
        if k == 1
            title('Joint Angles vs. Normalized Time');
            legend('Location', 'best');
        end
        if k == 3, xlabel('Normalized Process (0% - 100%)'); end
    end
    
    % --- Figure 3: 关节相空间 (Phase Portrait) - 速度平滑性 ---
    % 这是一个高级视图：看关节角(q) vs 关节角变化率(dq)
    % 混乱的线圈代表抖动，平滑的圆弧代表优秀的控制
    figure('Name', 'Joint Phase Portrait (Smoothness)', 'Color', 'w', 'Position', [150, 150, 1000, 300]);
    dq_rrt = diff(data_rrt.q_joints);
    dq_tssos = diff(data_tssos.q_joints);
    
    % 只画最活跃的关节2 (Elbow)
    subplot(1,2,1); hold on; grid on; title('RRT Phase Plane (Joint 2)');
    plot(data_rrt.q_joints(1:end-1, 2), dq_rrt(:, 2), 'g.-', 'Color', [0, 0.5, 0, 0.3]);
    xlabel('Angle q2'); ylabel('Delta q2 (Velocity Proxy)');
    
    subplot(1,2,2); hold on; grid on; title('TSSOS Phase Plane (Joint 2)');
    plot(data_tssos.q_joints(1:end-1, 2), dq_tssos(:, 2), 'b-o', 'LineWidth', 1.5);
    xlabel('Angle q2'); ylabel('Delta q2 (Velocity Proxy)');
end

% =============================================================
% 核心辅助函数
% =============================================================

function printTable(s)
    fprintf('\n');
    fprintf('====================================================================\n');
    fprintf('                        JOINT & SPACE COMPARISON                    \n');
    fprintf('====================================================================\n');
    fprintf('%-30s | %-15s | %-15s\n', 'Metric', 'MATLAB (RRT)', 'Julia (TSSOS)');
    fprintf('--------------------------------------------------------------------\n');
    fprintf('%-30s | %-15.4f | %-15.4f\n', 'Base Path Length (m)', s.rrt.base_len, s.tssos.base_len);
    fprintf('%-30s | %-15.4f | %-15.4f\n', 'End-Effector Path Length (m)', s.rrt.ee_len, s.tssos.ee_len);
    fprintf('%-30s | %-15.4f | %-15.4f\n', 'Total Joint Travel (rad)', s.rrt.joint_travel, s.tssos.joint_travel);
    fprintf('--------------------------------------------------------------------\n');
    fprintf('%-30s | %-15.4e | %-15.4e\n', 'Joint Smoothness (Cost)', s.rrt.smoothness_joint, s.tssos.smoothness_joint);
    fprintf('--------------------------------------------------------------------\n');
    fprintf('* Joint Smoothness: sum of squared accelerations (Lower is much better)\n');
    fprintf('====================================================================\n');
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
        d_r.rot_base = repmat(eye(3), [1,1,N]); 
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
            d_t.rot_base = repmat(eye(3), [1,1,N]);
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
        d_t.rot_base = repmat(eye(3), [1,1,N]);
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

function L = calcPathLength(pts)
    d = diff(pts, 1, 1);
    L = sum(sqrt(sum(d.^2, 2)));
end

function S = calcSmoothness(pts)
    if size(pts,1) < 3, S=0; return; end
    % 归一化步长影响 (RRT点多，TSSOS点少，直接求和不公平，求平均)
    acc = diff(pts, 2, 1); 
    S = sum(sum(acc.^2, 2)) / size(pts,1); 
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

function drawSphere(c, r)
    [x,y,z] = sphere(20);
    surf(x*r+c(1), y*r+c(2), z*r+c(3), 'FaceColor','r','FaceAlpha',0.1,'EdgeColor','none');
end