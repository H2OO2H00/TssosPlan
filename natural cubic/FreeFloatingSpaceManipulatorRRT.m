classdef FreeFloatingSpaceManipulatorRRT < handle
    % 自由浮动空间机械臂双向RRT轨迹规划类
    % 基于Tomasz Rybus 2019年论文实现
    
    properties
        % 系统参数
        satellite_mass          % 卫星质量 (kg)
        satellite_inertia       % 卫星转动惯量 (kg·m^2)
        satellite_dimensions    % 卫星外部尺寸 [X, Y] (m)
        joint1_position         % 第一个关节相对于卫星质心的位置 [X, Y] (m)
        
        % 机械臂参数
        link_lengths            % 连杆长度 [link1, link2] (m)
        link_masses             % 连杆质量 [link1, link2] (kg)
        link_com_positions      % 质心位置沿连杆方向 (m)
        link_inertias           % 连杆转动惯量 [link1, link2] (kg·m^2)
        joint_limits            % 关节角度限制 [min; max] (rad)
        
        % RRT参数
        n_ver                   % 树顶点数量
        k_bi                    % 双向连接频率
        k_RK                    % RK积分步数
        dt_RK                   % RK积分时间步长 (s)
        u_RRT                   % 控制扭矩幅值 (Nm)
        G_RRT                   % 控制增益
        h_RRT                   % 碰撞检测离散段数
        
        % 权重系数
        zeta = [0, 0, 1, 1]     % [ω, θ_dot, Θ, θ] 距离度量权重
        
        % 状态空间维度
        state_dim               % 状态向量维度
        
        % 树结构
        tree_A                  % 前向树
        tree_B                  % 后向树
        
        % 障碍物
        obstacles               % 障碍物列表
        
        % 关节数量
        n_joints = 2            % 2-DoF机械臂
    end
    
    methods
        % 构造函数
        function obj = FreeFloatingSpaceManipulatorRRT()
            % 设置默认参数 (来自论文表I和表II)
            obj.satellite_mass = 60;            % kg
            obj.satellite_inertia = 1.875;      % kg·m^2
            obj.satellite_dimensions = [0.5, 0.5]; % m
            obj.joint1_position = [0.4, 0];     % m
            
            % 2-DoF机械臂参数
            obj.link_lengths = [0.6, 0.6];      % m
            obj.link_masses = [4.5, 1.5];       % kg
            obj.link_com_positions = [0.3, 0.3]; % m
            obj.link_inertias = [0.135, 0.045]; % kg·m^2
            
            % 关节限制 (弧度)
            obj.joint_limits = [-150*pi/180, 150*pi/180; 
                               -170*pi/180, 150*pi/180];
            
            % RRT默认参数
            obj.n_ver = 10000;                  % 测试用较小值
            obj.k_bi = 2;
            obj.k_RK = 10;
            obj.dt_RK = 0.01;
            obj.u_RRT = 0.5;                    % Nm
            obj.G_RRT = -5;
            obj.h_RRT = 10;
            
            % 计算状态维度 (平面情况: ω_s + θ_dot(2) + Θ_s + θ(2) = 6)
            obj.state_dim = 1 + obj.n_joints + 1 + obj.n_joints;
            
            % 初始化障碍物
            obj.obstacles = [];
        end
        
        % 添加矩形障碍物
        function add_obstacle(obj, center, size, orientation)
            % center: [x, y] 中心位置 (m)
            % size: [width, height] 尺寸 (m)
            % orientation: 旋转角度 (rad)
            obj.obstacles = [obj.obstacles; {center, size, orientation}];
        end
        
        % 状态传播 (RK-IV积分)
        function x_new = propagate_state(obj, x_near, u)
            % x_near: 当前状态 [ω_s; θ_dot; Θ_s; θ] (6x1)
            % u: 控制扭矩 [u1, u2] (2x1)
            
            % 初始化状态
            x = x_near;
            
            % RK4积分 - 前半段: 常数扭矩
            for i = 1:obj.k_RK/2
                k1 = obj.system_dynamics(x, u);
                k2 = obj.system_dynamics(x + obj.dt_RK/2*k1, u);
                k3 = obj.system_dynamics(x + obj.dt_RK/2*k2, u);
                k4 = obj.system_dynamics(x + obj.dt_RK*k3, u);
                x = x + obj.dt_RK/6*(k1 + 2*k2 + 2*k3 + k4);
            end
            
            % RK4积分 - 后半段: 比例控制 (使速度接近零)
            for i = 1:obj.k_RK/2
                theta = x(4:5); % 关节角度
                u_feedback = obj.G_RRT * theta; % 2x1
                k1 = obj.system_dynamics(x, u_feedback);
                k2 = obj.system_dynamics(x + obj.dt_RK/2*k1, u_feedback);
                k3 = obj.system_dynamics(x + obj.dt_RK/2*k2, u_feedback);
                k4 = obj.system_dynamics(x + obj.dt_RK*k3, u_feedback);
                x = x + obj.dt_RK/6*(k1 + 2*k2 + 2*k3 + k4);
            end
            
            x_new = x;
        end
        
        % 系统动力学
        function x_dot = system_dynamics(obj, x, u)
            % x: 状态向量 [ω_s; θ_dot; Θ_s; θ]
            % u: 控制扭矩 [u1; u2]
            
            % 解耦状态向量
            omega_s = x(1);         % 卫星角速度 (标量)
            theta_dot = x(2:3);     % 关节角速度 (2x1)
            theta = x(4:5);         % 关节角度 (2x1)
            
            % 广义坐标 q = [Θ_s; θ] (3x1)
            % 广义速度 q_dot = [ω_s; theta_dot] (3x1)
            q_dot = [omega_s; theta_dot];
            
            % 计算质量矩阵 M(q) 和科里奥利矩阵 C(q, q_dot) (3x3)
            [M, C] = obj.compute_dynamics(theta, theta_dot);
            
            % 广义力 Q = [卫星力矩; 关节扭矩] (3x1)
            % 平面情况: 1个卫星旋转自由度 + 2个关节自由度
            Q = [0; u(1); u(2)]; % [H_s; u1; u2]
            
            % 加速度 q_ddot (3x1)
            q_ddot = M \ (Q - C * q_dot);
            
            % 状态导数 (6x1)
            % [ω_s_dot; θ_dot_dot; ω_s; θ_dot]
            x_dot = [q_ddot; q_dot];
        end
        
        % 计算动力学矩阵 (3x3)
        function [M, C] = compute_dynamics(obj, theta, theta_dot)
            % 简化动力学模型 (平面情况)
            % 广义坐标: [Θ_s; θ1; θ2]
            
            m_s = obj.satellite_mass;
            I_s = obj.satellite_inertia;
            m1 = obj.link_masses(1);
            m2 = obj.link_masses(2);
            I1 = obj.link_inertias(1);
            I2 = obj.link_inertias(2);
            l1 = obj.link_lengths(1);
            l2 = obj.link_lengths(2);
            r1 = obj.link_com_positions(1);
            r2 = obj.link_com_positions(2);
            
            % 质量矩阵 M (3x3)
            M = zeros(3, 3);
            
            % M(1,1): 卫星旋转惯性
            M(1,1) = I_s + I1 + I2 + m1*r1^2 + m2*(l1^2 + r2^2 + 2*l1*r2*cos(theta(2)));
            
            % M(1,2): 卫星-关节1耦合
            M(1,2) = I2 + m2*(r2^2 + l1*r2*cos(theta(2)));
            
            % M(1,3): 卫星-关节2耦合
            M(1,3) = I2 + m2*r2^2 + m2*l1*r2*cos(theta(2));
            
            % 对称部分
            M(2,1) = M(1,2);
            M(2,2) = I2 + m2*r2^2;
            M(2,3) = I2 + m2*r2^2;
            
            M(3,1) = M(1,3);
            M(3,2) = M(2,3);
            M(3,3) = I2 + m2*r2^2;
            
            % 科里奥利矩阵 C (3x3)
            C = zeros(3, 3);
            h = -m2*l1*r2*sin(theta(2));
            
            % C(1,2) 和 C(1,3) 依赖于关节速度
            C(1,2) = h*theta_dot(2);
            C(1,3) = h*(theta_dot(1) + theta_dot(2));
            
            % 对称部分
            C(2,1) = -h*theta_dot(1);
            C(3,1) = -h*theta_dot(1);
        end
        
        % 距离度量
        function d = distance_metric(obj, x1, x2)
            % 使用加权欧氏距离
            % 仅考虑卫星姿态和关节位置 (ω和θ_dot权重为0)
            
            % 提取相关分量
            % x = [ω_s; θ_dot; Θ_s; θ] (6x1)
            
            theta1 = x1(4:5);       % 关节角度 (2x1)
            theta2 = x2(4:5);       % 关节角度 (2x1)
            
            Theta_s1 = x1(3);       % 卫星姿态 (标量)
            Theta_s2 = x2(3);       % 卫星姿态 (标量)
            
            % 计算差值
            delta_theta = theta1 - theta2;          % (2x1)
            delta_Theta_s = Theta_s1 - Theta_s2;    % 标量
            
            % 加权距离 (仅姿态和关节位置)
            d = obj.zeta(3)*abs(delta_Theta_s) + obj.zeta(4)*norm(delta_theta);
        end
        
        % 寻找最近顶点
        function [idx_near, d_min] = find_nearest_vertex(obj, tree, x_goal)
            d_min = inf;
            idx_near = 1;
            
            for i = 1:tree.n_vertices
                d = obj.distance_metric(tree.vertices(i).state, x_goal);
                if d < d_min
                    d_min = d;
                    idx_near = i;
                end
            end
        end
        
        % 扩展树
        function [new_vertex, success] = extend_tree(obj, tree, x_near, x_goal)
            success = false;
            d_best = inf;
            x_best = [];
            u_best = zeros(obj.n_joints, 1);
            
            % 生成所有可能的控制组合 (2^n种)
            n_combinations = 2^obj.n_joints;
            
            for i = 1:n_combinations
                % 生成控制信号 (+u_RRT 或 -u_RRT)
                u = ones(obj.n_joints, 1) * obj.u_RRT; % (2x1)
                for j = 1:obj.n_joints
                    % 修复: 使用j而不是j-1，bitget位索引从1开始
                    if bitget(i-1, j)
                        u(j) = -u(j);
                    end
                end
                
                % 状态传播
                x_candid = obj.propagate_state(x_near, u);
                
                % 检查约束
                if ~obj.check_constraints(x_candid)
                    continue;
                end
                
                % 计算距离
                d = obj.distance_metric(x_candid, x_goal);
                
                if d < d_best
                    d_best = d;
                    x_best = x_candid;
                    u_best = u;
                end
            end
            
            if ~isempty(x_best)
                % 创建新顶点
                new_vertex.state = x_best;
                new_vertex.parent = tree.n_vertices;
                new_vertex.control = u_best;
                success = true;
            else
                new_vertex = [];
            end
        end
        
        % 检查约束
        function valid = check_constraints(obj, x)
            valid = true;
            
            % 检查关节限制
            theta = x(4:5);
            for i = 1:obj.n_joints
                if theta(i) < obj.joint_limits(i,1) || theta(i) > obj.joint_limits(i,2)
                    valid = false;
                    return;
                end
            end
            
            % 碰撞检测
            if obj.collision_check(x)
                valid = false;
            end
        end
        
        % 碰撞检测
        function collision = collision_check(obj, x)
            collision = false;
            
            % 计算正运动学
            [r_ee, r_joints] = obj.forward_kinematics(x);
            
            % 检查每个连杆
            for i = 1:obj.n_joints
                if i == 1
                    r_start = obj.joint1_position;
                    r_end = r_joints(:,1);
                else
                    r_start = r_joints(:,1);
                    r_end = r_ee;
                end
                
                % 离散化连杆
                for j = 1:obj.h_RRT
                    t = j / obj.h_RRT;
                    r_point = r_start + t * (r_end - r_start);
                    
                    % 检查与每个障碍物的碰撞
                    for k = 1:length(obj.obstacles)
                        obs = obj.obstacles{k};
                        if obj.point_in_rectangle(r_point, obs{1}, obs{2}, obs{3})
                            collision = true;
                            return;
                        end
                    end
                end
            end
        end
        
        % 正运动学
        function [r_ee, r_joints] = forward_kinematics(obj, x)
            theta = x(4:5);
            Theta_s = x(3);
            
            % 卫星姿态旋转矩阵
            R_s = [cos(Theta_s) -sin(Theta_s);
                   sin(Theta_s)  cos(Theta_s)];
            
            % 第一个关节位置
            r_j1 = obj.joint1_position;
            
            % 第二个关节位置
            r_j2 = r_j1 + R_s * [obj.link_lengths(1)*cos(theta(1));
                                 obj.link_lengths(1)*sin(theta(1))];
            
            % 末端执行器位置
            r_ee = r_j2 + R_s * [obj.link_lengths(2)*cos(theta(1)+theta(2));
                                 obj.link_lengths(2)*sin(theta(1)+theta(2))];
            
            r_joints = [r_j1, r_j2];
        end
        
        % 点在矩形内检测
        function inside = point_in_rectangle(obj, point, center, size, orientation)
            % 将点转换到障碍物坐标系
            R = [cos(-orientation) -sin(-orientation);
                 sin(-orientation) cos(-orientation)];
            p_local = R * (point - center);
            
            % 检查边界
            half_w = size(1)/2;
            half_h = size(2)/2;
            
            inside = abs(p_local(1)) <= half_w && abs(p_local(2)) <= half_h;
        end
        
        % 双向RRT主算法
        function trajectory = bidirectional_rrt(obj, x_initial, x_final)
            % 初始化树
            obj.tree_A = struct('vertices', [], 'n_vertices', 0);
            obj.tree_B = struct('vertices', [], 'n_vertices', 0);
            
            % 添加初始和最终状态
            initial_vertex.state = x_initial;
            initial_vertex.parent = 0;
            initial_vertex.control = zeros(obj.n_joints, 1);
            obj.tree_A.vertices = [obj.tree_A.vertices, initial_vertex];
            obj.tree_A.n_vertices = 1;
            
            final_vertex.state = x_final;
            final_vertex.parent = 0;
            final_vertex.control = zeros(obj.n_joints, 1);
            obj.tree_B.vertices = [obj.tree_B.vertices, final_vertex];
            obj.tree_B.n_vertices = 1;
            
            % RRT主循环
            for i_ver = 1:obj.n_ver
                % 双向连接
                if mod(i_ver, obj.k_bi) == 0
                    % 寻找最近顶点对
                    [idx_A, idx_B, d_AB] = obj.find_closest_pair();
                    
                    % 扩展两棵树
                    if idx_A <= obj.tree_A.n_vertices && idx_B <= obj.tree_B.n_vertices
                        x_A = obj.tree_A.vertices(idx_A).state;
                        x_B = obj.tree_B.vertices(idx_B).state;
                        
                        [new_vertex_A, success_A] = obj.extend_tree(obj.tree_A, x_A, x_B);
                        [new_vertex_B, success_B] = obj.extend_tree(obj.tree_B, x_B, x_A);
                        
                        if success_A
                            obj.tree_A.vertices = [obj.tree_A.vertices, new_vertex_A];
                            obj.tree_A.n_vertices = obj.tree_A.n_vertices + 1;
                        end
                        
                        if success_B
                            obj.tree_B.vertices = [obj.tree_B.vertices, new_vertex_B];
                            obj.tree_B.n_vertices = obj.tree_B.n_vertices + 1;
                        end
                    end
                else
                    % 随机扩展
                    x_rand = obj.random_state();
                    
                    % 扩展树A
                    [idx_near_A, ~] = obj.find_nearest_vertex(obj.tree_A, x_rand);
                    if idx_near_A <= obj.tree_A.n_vertices
                        x_near_A = obj.tree_A.vertices(idx_near_A).state;
                        [new_vertex_A, success_A] = obj.extend_tree(obj.tree_A, x_near_A, x_rand);
                        
                        if success_A
                            obj.tree_A.vertices = [obj.tree_A.vertices, new_vertex_A];
                            obj.tree_A.n_vertices = obj.tree_A.n_vertices + 1;
                        end
                    end
                    
                    % 扩展树B
                    [idx_near_B, ~] = obj.find_nearest_vertex(obj.tree_B, x_rand);
                    if idx_near_B <= obj.tree_B.n_vertices
                        x_near_B = obj.tree_B.vertices(idx_near_B).state;
                        [new_vertex_B, success_B] = obj.extend_tree(obj.tree_B, x_near_B, x_rand);
                        
                        if success_B
                            obj.tree_B.vertices = [obj.tree_B.vertices, new_vertex_B];
                            obj.tree_B.n_vertices = obj.tree_B.n_vertices + 1;
                        end
                    end
                end
                
                % 显示进度
                if mod(i_ver, 5000) == 0
                    fprintf('已处理 %d/%d 个顶点...\n', i_ver, obj.n_ver);
                end
            end
            
            % 寻找最佳连接点
            [idx_A, idx_B, d_AB] = obj.find_closest_pair();
            fprintf('最小距离 d_AB = %.6f\n', d_AB);
            
            % 重建轨迹
            trajectory = obj.reconstruct_trajectory(idx_A, idx_B);
        end
        
        % 寻找最近顶点对
        function [idx_A, idx_B, d_min] = find_closest_pair(obj)
            d_min = inf;
            idx_A = 1;
            idx_B = 1;
            
            for i = 1:obj.tree_A.n_vertices
                for j = 1:obj.tree_B.n_vertices
                    d = obj.distance_metric(obj.tree_A.vertices(i).state, obj.tree_B.vertices(j).state);
                    if d < d_min
                        d_min = d;
                        idx_A = i;
                        idx_B = j;
                    end
                end
            end
        end
        
        % 随机状态采样
        function x_rand = random_state(obj)
            % 在状态空间中随机采样
            x_rand = zeros(obj.state_dim, 1);
            
            % 卫星角速度 (设为0附近)
            x_rand(1) = 0;
            
            % 关节角速度 (设为0)
            x_rand(2:3) = 0;
            
            % 卫星姿态 (随机在[-π, π])
            x_rand(3) = (rand() - 0.5) * 2 * pi;
            
            % 关节角度 (在限制范围内)
            for i = 1:obj.n_joints
                range = obj.joint_limits(i,2) - obj.joint_limits(i,1);
                x_rand(3+i) = obj.joint_limits(i,1) + rand() * range;
            end
        end
        
        % 重建轨迹
        function trajectory = reconstruct_trajectory(obj, idx_A, idx_B)
            % 从树A重建前向轨迹
            trajectory_A = [];
            idx = idx_A;
            while idx ~= 0
                vertex = obj.tree_A.vertices(idx);
                trajectory_A = [vertex.state, trajectory_A];
                idx = vertex.parent;
            end
            
            % 从树B重建后向轨迹
            trajectory_B = [];
            idx = idx_B;
            while idx ~= 0
                vertex = obj.tree_B.vertices(idx);
                trajectory_B = [vertex.state, trajectory_B];
                idx = vertex.parent;
            end
            
            % 连接轨迹 (确保连续性)
            if ~isempty(trajectory_A) && ~isempty(trajectory_B)
                % 调整后向轨迹的关节角度以匹配前向轨迹终点
                theta_offset = trajectory_A(4:5, end) - trajectory_B(4:5, 1);
                trajectory_B(4:5, :) = trajectory_B(4:5, :) + theta_offset;
            end
            
            % 合并轨迹
            trajectory = [trajectory_A, trajectory_B];
            
            % 平滑处理
            trajectory = obj.smooth_trajectory(trajectory);
            
            % 最终碰撞检查
            if obj.check_trajectory_collision(trajectory)
                warning('平滑后的轨迹存在碰撞！');
            end
        end
        
        % 轨迹碰撞检查
        function collision = check_trajectory_collision(obj, trajectory)
            collision = false;
            for i = 1:size(trajectory, 2)
                if obj.collision_check(trajectory(:,i))
                    collision = true;
                    return;
                end
            end
        end
        
        % 轨迹平滑
        function smoothed_traj = smooth_trajectory(obj, trajectory)
            % 简单的移动平均平滑
            window_size = 5;
            n_points = size(trajectory, 2);
            smoothed_traj = trajectory;
            
            for i = 1:size(trajectory, 1)
                smoothed_traj(i,:) = movmean(trajectory(i,:), window_size);
            end
        end
        
        % 可视化
        function visualize(obj, trajectory)
            figure('Name', '自由浮动空间机械臂RRT轨迹规划', 'Position', [100, 100, 1200, 800]);
            
            % 创建子图
            subplot(2,2,1);
            obj.plot_workspace(trajectory);
            title('工作空间轨迹');
            
            subplot(2,2,2);
            obj.plot_joint_space(trajectory);
            title('关节空间轨迹');
            
            subplot(2,2,3);
            plot(trajectory(4,:) * 180/pi, 'b-', 'LineWidth', 1.5);
            hold on;
            plot(trajectory(5,:) * 180/pi, 'r--', 'LineWidth', 1.5);
            xlabel('时间步');
            ylabel('关节角度 (deg)');
            legend('关节1', '关节2');
            title('关节角度变化');
            grid on;
            
            subplot(2,2,4);
            plot(trajectory(3,:) * 180/pi, 'k-', 'LineWidth', 1.5);
            xlabel('时间步');
            ylabel('卫星姿态 (deg)');
            title('卫星姿态变化');
            grid on;
            
            sgtitle('双向RRT轨迹规划结果');
        end
        
        % 绘制工作空间
        function plot_workspace(obj, trajectory)
            % 绘制障碍物
            for i = 1:length(obj.obstacles)
                obs = obj.obstacles{i};
                center = obs{1};
                size = obs{2};
                orientation = obs{3};
                
                % 计算矩形顶点
                corners = [-size(1)/2, -size(2)/2;
                           size(1)/2, -size(2)/2;
                           size(1)/2, size(2)/2;
                           -size(1)/2, size(2)/2;
                           -size(1)/2, -size(2)/2]';
                
                % 旋转和平移
                R = [cos(orientation) -sin(orientation);
                     sin(orientation) cos(orientation)];
                corners = R * corners + center * ones(1, size(corners,2));
                
                fill(corners(1,:), corners(2,:), [0.8 0.2 0.2], 'FaceAlpha', 0.5);
                hold on;
            end
            
            % 绘制末端执行器轨迹
            n_steps = size(trajectory, 2);
            r_ee_path = zeros(2, n_steps);
            for i = 1:n_steps
                [r_ee, ~] = obj.forward_kinematics(trajectory(:,i));
                r_ee_path(:,i) = r_ee;
            end
            
            plot(r_ee_path(1,:), r_ee_path(2,:), 'b-', 'LineWidth', 2);
            plot(r_ee_path(1,1), r_ee_path(2,1), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
            plot(r_ee_path(1,end), r_ee_path(2,end), 'r*', 'MarkerSize', 15);
            
            % 绘制卫星
            sat_pos = [0, 0]; % 简化: 卫星质心在原点
            rectangle('Position', [sat_pos(1)-obj.satellite_dimensions(1)/2, ...
                                    sat_pos(2)-obj.satellite_dimensions(2)/2, ...
                                    obj.satellite_dimensions(1), obj.satellite_dimensions(2)], ...
                      'FaceColor', [0.2 0.2 0.8], 'EdgeColor', 'k', 'LineWidth', 2);
            
            axis equal;
            grid on;
            xlabel('X (m)');
            ylabel('Y (m)');
            legend('障碍物', '末端轨迹', '起始点', '目标点', '卫星');
        end
        
        % 绘制关节空间
        function plot_joint_space(obj, trajectory)
            theta1 = trajectory(4,:) * 180/pi;
            theta2 = trajectory(5,:) * 180/pi;
            
            plot(theta1, theta2, 'b-', 'LineWidth', 2);
            hold on;
            plot(theta1(1), theta2(1), 'go', 'MarkerSize', 10);
            plot(theta1(end), theta2(end), 'r*', 'MarkerSize', 15);
            
            % 绘制关节限制
            plot([obj.joint_limits(1,1), obj.joint_limits(1,2)] * 180/pi, ...
                 [obj.joint_limits(2,1), obj.joint_limits(2,1)] * 180/pi, 'r--', 'LineWidth', 1.5);
            plot([obj.joint_limits(1,1), obj.joint_limits(1,2)] * 180/pi, ...
                 [obj.joint_limits(2,2), obj.joint_limits(2,2)] * 180/pi, 'r--', 'LineWidth', 1.5);
            plot([obj.joint_limits(1,1), obj.joint_limits(1,1)] * 180/pi, ...
                 [obj.joint_limits(2,1), obj.joint_limits(2,2)] * 180/pi, 'r--', 'LineWidth', 1.5);
            plot([obj.joint_limits(1,2), obj.joint_limits(1,2)] * 180/pi, ...
                 [obj.joint_limits(2,1), obj.joint_limits(2,2)] * 180/pi, 'r--', 'LineWidth', 1.5);
            
            xlabel('关节1角度 (deg)');
            ylabel('关节2角度 (deg)');
            title('关节空间轨迹');
            grid on;
            legend('轨迹', '起始点', '目标点', '关节限制');
        end
    end
end