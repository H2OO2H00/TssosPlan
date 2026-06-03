function SpaceRobotRRT
    % 初始化环境和参数
    clc; clear; close all;
    
    % --- 系统参数 (基于 Table I & II [cite: 330-333]) ---
    sys.m_base = 60;       % 卫星基座质量 (kg)
    sys.I_base = 1.875;    % 卫星基座转动惯量 (kg*m^2)
    sys.dim_base = 0.5;    % 卫星基座尺寸 (m, 正方形)
    sys.base_h_dist = 0.4; % 关节1相对于质心的距离 (m)
    
    sys.l1 = 0.6; sys.m1 = 4.5; sys.I1 = 0.135; sys.c1 = 0.3; % Link 1
    sys.l2 = 0.6; sys.m2 = 1.5; sys.I2 = 0.045; sys.c2 = 0.3; % Link 2
    
    % --- 障碍物定义 (基于 Section 5 [cite: 365]) ---
    % 格式: [x, y, width, height]
    obstacle = [0.895 - 0.05, 0.025 - 0.05, 0.1, 0.1]; % 修正中心到左下角
    
    % --- 初始状态和目标状态 ---
    % 状态向量 q = [theta_base, theta_1, theta_2] (弧度)
    % 注意：基座位置 (x,y) 不是独立变量，因为质心(CM)固定 [cite: 210]
    
    % 初始状态 [cite: 364]
    q_start = [0, 0.982, -2.608]; 
    
    % 目标状态 [cite: 367]
    % 论文给出了目标末端位置和基座姿态，这里我们需要逆解或直接设定对应的关节角
    % 为了简化演示，这里使用论文结果中提到的目标近似关节角
    q_goal = [0.349, 0.137, -1.521]; % 对应 theta_base ~ 20度 [cite: 672, 685]
    
    % RRT 参数
    step_size = 0.1;      % 扩展步长
    max_iter = 3000;      % 最大迭代次数
    xy_limits = [-0.5, 1.5; -0.5, 1.0]; % 绘图限制
    
    % --- 初始化树 ---
    TreeA.q = q_start;    % 起点树
    TreeA.parent = 0;
    
    TreeB.q = q_goal;     % 终点树
    TreeB.parent = 0;
    
    % --- 主循环: Bi-directional RRT [cite: 237] ---
    figure(1); hold on; axis equal; grid on;
    xlim(xy_limits(1,:)); ylim(xy_limits(2,:));
    draw_obstacle(obstacle);
    xlabel('X (m)'); ylabel('Y (m)');
    title('Bi-directional RRT for Free-Floating Manipulator ');
    
    connected = false;
    final_path = [];
    
    for i = 1:max_iter
        % 1. 随机采样 [cite: 240]
        if rand < 0.1
            q_rand = q_goal; % 目标偏向采样
        else
            q_rand = [(rand*2*pi)-pi, (rand*2*pi)-pi, (rand*2*pi)-pi]; 
        end
        
        % 2. 扩展 Tree A
        [idx_near_A, q_near_A] = nearest_neighbor(TreeA, q_rand);
        [q_new_A, valid_A] = steer_dynamic(sys, q_near_A, q_rand, step_size, obstacle);
        
        if valid_A
            TreeA = add_node(TreeA, q_new_A, idx_near_A);
            % 绘图更新
            p1 = get_ee_pos(sys, q_near_A);
            p2 = get_ee_pos(sys, q_new_A);
            plot([p1(1) p2(1)], [p1(2) p2(2)], 'b-'); drawnow limitrate;
            
            % 3. 尝试连接 Tree B 到 q_new_A
            [idx_near_B, q_near_B] = nearest_neighbor(TreeB, q_new_A);
            [q_new_B, valid_B] = steer_dynamic(sys, q_near_B, q_new_A, step_size, obstacle);
            
            if valid_B
                % 检查是否连接成功（距离足够小）
                dist = norm(q_new_A(2:3) - q_new_B(2:3)); % 主要检查关节角距离
                if dist < step_size
                    TreeB = add_node(TreeB, q_new_B, idx_near_B);
                    final_path = generate_path(TreeA, TreeB, size(TreeA.q, 1), size(TreeB.q, 1));
                    connected = true;
                    disp(['Path found at iteration: ', num2str(i)]);
                    break;
                end
            end
        end
        
        % 4. 交换树 (双向扩展平衡)
        temp = TreeA; TreeA = TreeB; TreeB = temp;
    end
    
    if connected
        visualize_path(sys, final_path, obstacle);
    else
        disp('Failed to find a path.');
    end
end

% --- 辅助函数：动力学与运动学 ---

function [q_new, valid] = steer_dynamic(sys, q_from, q_target, step_size, obs)
    % 模拟动力学扩展
    vec = q_target - q_from;
    dist = norm(vec);
    
    % 1. 计算新状态 q_new
    if dist > step_size
        d_theta_arm = (vec(2:3) / dist) * step_size; 
        J_coupling = calculate_coupling(sys, q_from); 
        d_base = - (J_coupling * d_theta_arm');
        q_new = q_from + [d_base, d_theta_arm(1), d_theta_arm(2)];
    else
        q_new = q_target;
    end
    
    % 2. 【关键修复】中间路径连续碰撞检测 (Continuous Collision Detection)
    valid = true;
    
    % 我们将这一步细分为 n_checks 个微小步骤进行检查
    % 步长越大，需要的检查点越多。这里设为 10 次检查非常安全。
    n_checks = 30; 
    
    for k = 1:n_checks
        % 线性插值计算中间状态
        q_interp = q_from + (q_new - q_from) * (k / n_checks);
        
        % 检查这个中间状态是否碰撞
        if check_collision(sys, q_interp, obs)
            valid = false;
            return; % 一旦中间碰到，整个扩展无效，立即退出
        end
        
        % 同时检查中间状态的关节限位
        if abs(q_interp(2)) > deg2rad(150) || q_interp(3) > deg2rad(150) || q_interp(3) < deg2rad(-170)
            valid = false;
            return;
        end
    end
end

function J_coup = calculate_coupling(sys, q)
    % 这是一个简化的耦合惯量计算，用于演示基座如何响应机械臂运动
    % 真实计算需要完整的 Mass Matrix (Eq 15 [cite: 161])
    % 这里根据机械臂当前的伸展程度估算对基座的反作用影响
    
    % 粗略近似：当手臂伸直时转动惯量最大，对基座影响最大
    theta2 = q(3);
    eff_inertia = (sys.m1 * sys.c1^2 + sys.I1) + (sys.m2 * (sys.l1^2 + sys.c2^2 + 2*sys.l1*sys.c2*cos(theta2)) + sys.I2);
    
    % 耦合比率
    ratio = eff_inertia / (sys.I_base + eff_inertia); 
    J_coup = [ratio * 0.5, ratio * 0.8]; % 对关节1和关节2的敏感度不同
end

function [pos_nodes] = get_kinematics(sys, q)
    % 计算所有关键点的位置（基座，关节1，关节2，末端）
    % 必须先计算基座位置，保证系统质心(CM)在原点 
    
    tb = q(1); t1 = q(2); t2 = q(3);
    
    % 局部坐标
    base_com_loc = [0;0];
    j1_loc = [sys.base_h_dist; 0];
    l1_com_loc = [sys.base_h_dist + sys.c1*cos(t1); sys.c1*sin(t1)];
    j2_loc = [sys.base_h_dist + sys.l1*cos(t1); sys.l1*sin(t1)];
    l2_com_loc = j2_loc + [sys.c2*cos(t1+t2); sys.c2*sin(t1+t2)];
    ee_loc = j2_loc + [sys.l2*cos(t1+t2); sys.l2*sin(t1+t2)];
    
    % 计算当前构型下的总质心位置 (相对于基座中心)
    moment_sum = sys.m_base * base_com_loc + ...
                 sys.m1 * l1_com_loc + ...
                 sys.m2 * l2_com_loc;
    total_mass = sys.m_base + sys.m1 + sys.m2;
    cm_offset = moment_sum / total_mass;
    
    % 确定基座在惯性系中的位置 (使系统CM在 0,0)
    % 旋转矩阵 (基座姿态)
    R = [cos(tb), -sin(tb); sin(tb), cos(tb)];
    
    base_pos_inertial = - (R * cm_offset);
    
    % 变换所有点到惯性系
    p_base = base_pos_inertial;
    p_j1 = base_pos_inertial + R * j1_loc;
    p_j2 = base_pos_inertial + R * j2_loc;
    p_ee = base_pos_inertial + R * ee_loc;
    
    pos_nodes = [p_base, p_j1, p_j2, p_ee];
end

function pos = get_ee_pos(sys, q)
    nodes = get_kinematics(sys, q);
    pos = nodes(:, 4)';
end

function collision = check_collision(sys, q, obs)
    % 获取当前构型下的关键节点位置
    nodes = get_kinematics(sys, q);
    p_base = nodes(:,1); 
    p_j1 = nodes(:,2); 
    p_j2 = nodes(:,3); 
    p_ee = nodes(:,4);
    
    % 1. 检查基座中心 (或者可以改为检查基座四角)
    % 为了更精确，这里检查基座的四个角
    base_corners = get_base_corners(sys, p_base, q(1));
    for k=1:4
        if is_in_box(base_corners(:,k), obs), collision = true; return; end
    end
    
    % 2. 检查连杆 (提高采样密度)
    % 论文中使用 h_RRT = 10 ，即把杆分为10段。
    % 考虑到障碍物只有0.1m，我们使用更高的采样率以防漏检。
    num_samples = 15; % 增加采样点：0.6m / 15 = 0.04m < 0.1m (障碍物尺寸)
    
    % Link 1 检测 (Joint 1 -> Joint 2)
    for k=0:num_samples
        pt = p_j1 + (p_j2 - p_j1) * (k/num_samples);
        if is_in_box(pt, obs), collision = true; return; end
    end
    
    % Link 2 检测 (Joint 2 -> End Effector)
    for k=0:num_samples
        pt = p_j2 + (p_ee - p_j2) * (k/num_samples);
        if is_in_box(pt, obs), collision = true; return; end
    end
    
    collision = false;
end

function hit = is_in_box(pt, box)
    % box = [x, y, w, h]
    hit = pt(1) >= box(1) && pt(1) <= box(1)+box(3) && ...
          pt(2) >= box(2) && pt(2) <= box(2)+box(4);
end

% --- RRT 基础操作 ---

function [idx, q_near] = nearest_neighbor(tree, q_sample)
    % 简单的欧氏距离 (基于 Eq 21 的简化版 [cite: 247])
    % 这里主要权重在关节角，因为基座是被动的
    dists = sum((tree.q(:, 2:3) - q_sample(2:3)).^2, 2);
    [~, idx] = min(dists);
    q_near = tree.q(idx, :);
end

function tree = add_node(tree, q_new, parent_idx)
    tree.q = [tree.q; q_new];
    tree.parent = [tree.parent; parent_idx];
end

function path = generate_path(TreeA, TreeB, idxA, idxB)
    % 回溯路径 [cite: 327]
    pathA = []; curr = idxA;
    while curr ~= 0
        pathA = [TreeA.q(curr, :); pathA];
        curr = TreeA.parent(curr);
    end
    
    pathB = []; curr = idxB;
    while curr ~= 0
        pathB = [pathB; TreeB.q(curr, :)];
        curr = TreeB.parent(curr);
    end
    
    path = [pathA; pathB];
end

% --- 绘图 ---

function draw_obstacle(obs)
    rectangle('Position', obs, 'FaceColor', [0.8 0.2 0.2], 'EdgeColor', 'k');
end

function visualize_path(sys, path, obs)
    figure(2); clf; hold on; axis equal; grid on;
    
    % --- 绘图设置 ---
    draw_animation = false;  % 【开关】 true=播放动画, false=绘制静态频闪图
    strobe_frames = 6;      % 如果是静态图，绘制多少个关键帧
    % ----------------
    
    draw_obstacle(obs);
    xlim([-0.8 1.8]); ylim([-0.8 1.2]); % 稍微扩大视野
    xlabel('X [m]'); ylabel('Y [m]');
    title('Final Trajectory Visualization');
    
    % 1. 绘制末端轨迹线 (Green Dashed Line)
    ee_traj = [];
    for i = 1:size(path, 1)
        nodes = get_kinematics(sys, path(i,:));
        ee_traj = [ee_traj; nodes(:,4)'];
    end
    plot(ee_traj(:,1), ee_traj(:,2), 'g--', 'LineWidth', 1.5, 'DisplayName', 'EE Trajectory');
    
    % 2. 绘制系统质心 (应始终在 0,0)
    plot(0, 0, 'k+', 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'System CM');

    if draw_animation
        % === 动画模式 ===
        h_base = patch('XData',[],'YData',[],'FaceColor',[0.7 0.7 0.9],'FaceAlpha',0.8);
        h_arm = plot([],[], 'k-o', 'LineWidth', 2, 'MarkerFaceColor','k');
        h_link0 = plot([],[], 'Color', [0.5 0.5 0.5], 'LineWidth', 3); % 基座到关节1的连接杆
        
        for i = 1:5:size(path,1) % 每5步刷新一次
            nodes = get_kinematics(sys, path(i,:));
            
            % 更新基座
            corners = get_base_corners(sys, nodes(:,1), path(i,1));
            set(h_base, 'XData', corners(1,:), 'YData', corners(2,:));
            
            % 更新连接杆 (基座中心 -> 关节1)
            set(h_link0, 'XData', [nodes(1,1) nodes(1,2)], 'YData', [nodes(2,1) nodes(2,2)]);
            
            % 更新机械臂 (关节1 -> 关节2 -> 末端)
            set(h_arm, 'XData', nodes(1, 2:4), 'YData', nodes(2, 2:4));
            
            title(sprintf('Time Step: %d / %d', i, size(path,1)));
            drawnow limitrate;
            pause(0.01);
        end
    else
        % === 静态关键帧模式 (Stroboscopic) ===
        indices = round(linspace(1, size(path,1), strobe_frames));
        
        for k = 1:length(indices)
            i = indices(k);
            nodes = get_kinematics(sys, path(i,:));
            
            % 透明度随时间增加
            alpha = 0.3 + 0.7 * (k/length(indices));
            
            % 绘制基座
            corners = get_base_corners(sys, nodes(:,1), path(i,1));
            patch(corners(1,:), corners(2,:), [0.2 0.2 0.8], 'FaceAlpha', alpha, 'EdgeColor', 'none');
            
            % 绘制连接杆 (Base -> J1)
            plot([nodes(1,1) nodes(1,2)], [nodes(2,1) nodes(2,2)], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2);
            
            % 绘制机械臂
            plot(nodes(1, 2:4), nodes(2, 2:4), 'k-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'k', 'MarkerSize', 4);
        end
    end
    
    % 总是高亮起点和终点
    nodes_s = get_kinematics(sys, path(1,:));
    plot(nodes_s(1,4), nodes_s(2,4), 'gs', 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Start');
    nodes_g = get_kinematics(sys, path(end,:));
    plot(nodes_g(1,4), nodes_g(2,4), 'rs', 'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', 'Goal');
    
    legend off; % 避免遮挡
end

% --- 辅助函数：获取基座四角坐标 ---
function corners = get_base_corners(sys, center, angle)
    hw = sys.dim_base / 2;
    base_x = [-hw, hw, hw, -hw];
    base_y = [-hw, -hw, hw, hw];
    R = [cos(angle) -sin(angle); sin(angle) cos(angle)];
    corners = R * [base_x; base_y] + center;
end

