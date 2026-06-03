function VizSOS_Final(mat_filename)
    % VizSOS_Final('log_smooth_result.mat')
    % 读取 Julia 导出的结构化数据进行可视化
    
    clc; close all;
    
    if nargin < 1, mat_filename = 'log_smooth_result.mat'; end
    if ~isfile(mat_filename), error('文件未找到'); end
    
    fprintf('Loading %s ...\n', mat_filename);
    data = load(mat_filename);
    if isfield(data, 'log'), data = data.log; end
    
    % --- 1. 直接读取矩阵 (无需解析 sol 向量) ---
    dof  = double(data.dof);
    Time = double(data.Time);
    S    = double(data.S);
    SCALE = 1.0 / S;
    
    % 直接获取 Julia 整理好的矩阵
    p_basic = data.p_basic; % [Time x 3]
    R_basic = data.R_basic; % [Time x 3 x 3] (可能需要 permute)
    c_vals  = data.c;       % [Time x dof]
    s_vals  = data.s;       % [Time x dof]
    
    rrt_path = [];
    if isfield(data, 'rrt_ref'), rrt_path = data.rrt_ref; end
    
    % --- 2. 维度检查与自检 ---
    % Julia: [Time, 3, 3] -> MATLAB load 后通常维度顺序保持
    % 检查 p_basic
    if size(p_basic, 1) ~= Time
        warning('p_basic 维度似乎反了，正在转置...');
        p_basic = p_basic';
    end
    
    % 自检 c^2 + s^2
    check = c_vals.^2 + s_vals.^2;
    err = max(abs(check(:) - 1.0));
    fprintf('Sin/Cos 误差检测: Max Error = %.6e\n', err);
    if err > 1e-2
        warning('误差依然很大！请检查 Julia 求解器是否真的收敛 (flag=1)。');
    else
        fprintf('数据完整性校验通过。\n');
    end
    
    % --- 3. 还原真实物理量 ---
    pos_sos_real = p_basic * SCALE;
    q_sos = atan2(s_vals, c_vals);
    
    % --- 4. 绘图 ---
    figure('Color','w', 'Position', [100, 100, 1200, 500]);
    
    % 子图1: 3D 轨迹
    subplot(1, 2, 1); hold on; grid on; axis equal; view(3);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('3D Path Comparison');
    
    % 画 RRT
    if ~isempty(rrt_path)
        p_rrt = rrt_path(:, 1:3) * SCALE;
        plot3(p_rrt(:,1), p_rrt(:,2), p_rrt(:,3), 'k--o', 'LineWidth', 1, 'DisplayName', 'RRT Ref');
    end
    
    % 画 SOS
    plot3(pos_sos_real(:,1), pos_sos_real(:,2), pos_sos_real(:,3), 'b-o', 'LineWidth', 2, 'MarkerFaceColor','b', 'DisplayName', 'SOS Smooth');
    
    % 画障碍物
    if isfield(data, 'obstacles')
        obs = data.obstacles;
        if isstruct(obs), c=obs(1).center; r=obs(1).radius;
        elseif iscell(obs), c=obs{1}.center; r=obs{1}.radius;
        else, c=[0,0,0]; r=0.1; end
        [x,y,z] = sphere(20);
        surf(x*r*SCALE+c(1)*SCALE, y*r*SCALE+c(2)*SCALE, z*r*SCALE+c(3)*SCALE, ...
            'FaceColor', 'r', 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', 'Obstacle');
    end
    legend;
    
    % 子图2: 关节角
    subplot(1, 2, 2); hold on; grid on;
    title('Joint Angles');
    colors = lines(dof);
    time_ax = 1:Time;
    
    for k=1:dof
        plot(time_ax, q_sos(:,k), 'Color', colors(k,:), 'LineWidth', 2, 'DisplayName', sprintf('J%d SOS', k));
        if ~isempty(rrt_path) && size(rrt_path,2) >= 6+k
            plot(time_ax, rrt_path(:,6+k), '--', 'Color', colors(k,:), 'LineWidth', 1, 'DisplayName', sprintf('J%d RRT', k));
        end
    end
    legend;
end