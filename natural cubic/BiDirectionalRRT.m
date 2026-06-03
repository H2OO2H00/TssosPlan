classdef BiDirectionalRRT
    % BiDirectionalRRT - 完善碰撞检测的双向RRT算法类
    
    properties
        % 树结构
        TreeA;           % 从初始状态构建的树
        TreeB;           % 从目标状态构建的树
        n_ver;           % 树中顶点的最大数量
        k_bi;            % 双向连接频率
        
        % 状态向量参数
        state_dim;        % 状态向量维度
        zeta;            % 距离度量权重系数
        
        % 控制参数
        u_RRT;           % 控制扭矩常量
        G_RRT;           % 控制增益
        k_RK;            % RK-IV方法步数
        t_RK;            % RK-IV时间步长
        
        % 系统参数
        satellite_mass;   
        satellite_inertia;
        manipulator_dof;  
        joint_limits;     % 关节位置限制
        link_lengths;    % 机械臂连杆长度
        link_masses;      % 机械臂连杆质量
        
        % 障碍物信息
        obstacles;       
        h_RRT;           % 碰撞检测分段数
        
        % 轨迹输出
        trajectory;      
        control_torques; 
        
        % 状态空间边界
        state_bounds;    
        
        % 算法性能统计
        computation_time; % 计算时间统计
        iteration_count;  % 迭代次数统计
        success_flag;     % 成功标志
        
        % 新增碰撞检测相关属性
        collision_check_points; % 每个连杆的碰撞检测点数
        safety_margin;          % 安全边界
    end
    
    methods
        function obj = BiDirectionalRRT(sat_mass, sat_inertia, dof, joint_lims, obstacles, link_lengths, link_masses)
            % 构造函数：支持连杆参数从外部输入
            % 修改点1: 增加link_lengths和link_masses作为可选参数
            if nargin < 5
                obstacles = [];
            end
            if nargin < 6 || isempty(link_lengths)
                % 修改点2: 设置默认连杆长度，但允许外部覆盖
                link_lengths = 0.6 * ones(1, dof);
            end
            if nargin < 7 || isempty(link_masses)
                % 修改点3: 设置默认连杆质量，但允许外部覆盖
                link_masses = [4.5, 1.5]; 
            end
            
            % 基本参数赋值
            obj.satellite_mass = sat_mass;
            obj.satellite_inertia = sat_inertia;
            obj.manipulator_dof = dof;
            obj.joint_limits = joint_lims;
            obj.link_lengths = link_lengths;
            obj.link_masses = link_masses;
            
            % 完善障碍物处理
            if isempty(obstacles)
                obj.obstacles = struct('type', 'circle', 'center', [0, 0], 'radius', 0.5);
            else
                obj.obstacles = obstacles;
            end
            
            % 算法参数设置
            obj.n_ver = 10000;
            obj.k_bi = 3;
            obj.u_RRT = 0.5;
            obj.G_RRT = -5;
            obj.k_RK = 10;
            obj.t_RK = 0.01;
            obj.h_RRT = 10;
            
            % 碰撞检测参数
            obj.collision_check_points = 10;
            obj.safety_margin = 0.05;
            
            % 状态维度计算
            obj.state_dim = 1 + dof + 1 + dof;
            obj.zeta = [0.2, 0.2, 0.3, 0.3];
            
            % 设置状态空间边界
            obj.state_bounds.omega_min = -0.001;
            obj.state_bounds.omega_max = 0.001;
            obj.state_bounds.thetadot_min = -0.002;
            obj.state_bounds.thetadot_max = 0.002;
            obj.state_bounds.theta_min = joint_lims(:,1)';
            obj.state_bounds.theta_max = joint_lims(:,2)';
            
            % 初始化变量
            obj.TreeA = [];
            obj.TreeB = [];
            obj.trajectory = [];
            obj.control_torques = [];
            obj.computation_time = 0;
            obj.iteration_count = 0;
            obj.success_flag = false;
        end
        
        % 以下方法保持不变（为节省空间省略重复代码，实际输出需完整）
        function x_rand = randomState(obj)
            omega_s = obj.state_bounds.omega_min + ...
                     (obj.state_bounds.omega_max - obj.state_bounds.omega_min) * rand();
            theta_dot = obj.state_bounds.thetadot_min + ...
                       (obj.state_bounds.thetadot_max - obj.state_bounds.thetadot_min) * ...
                       rand(obj.manipulator_dof, 1);
            Theta_s = -pi + 2*pi*rand();
            theta = zeros(obj.manipulator_dof, 1);
            for i = 1:obj.manipulator_dof
                theta(i) = obj.state_bounds.theta_min(i) + ...
                          (obj.state_bounds.theta_max(i) - obj.state_bounds.theta_min(i)) * rand();
            end
            x_rand = [omega_s; theta_dot; Theta_s; theta];
        end
        
        function [traj, control, success] = buildBiRRT(obj, x_init, x_goal)
            fprintf('开始构建双向RRT树...\n');
            t_start = tic;
            dist = inf;
            min_dist = inf;
            success = false;
            idx_A = [];
            idx_B = [];
            x_A = [];
            x_B = [];
            
            if isempty(x_init) || isempty(x_goal)
                error('初始状态或目标状态为空');
            end
            if length(x_init) ~= obj.state_dim || length(x_goal) ~= obj.state_dim
                error('状态向量维度错误: 期望 %d, 实际: x_init=%d, x_goal=%d', ...
                    obj.state_dim, length(x_init), length(x_goal));
            end
            
            obj.TreeA = struct('state', x_init, 'parent', 0, 'index', 1);
            obj.TreeB = struct('state', x_goal, 'parent', 0, 'index', 1);
            treeA_size = 1;
            treeB_size = 1;
            
            for i_ver = 1:obj.n_ver
                obj.iteration_count = i_ver;
                if mod(i_ver, 100) == 0
                    fprintf('进度: %d/%d\n', i_ver, obj.n_ver);
                end
                try
                    if mod(i_ver, obj.k_bi) == 0
                        [x_A, idx_A, x_B, idx_B, min_dist] = obj.findClosestPair();
                        if ~isempty(x_A) && min_dist < 10.0
                            x_goal_A = x_B;
                            x_near_A = x_A;
                            x_goal_B = x_A;
                            x_near_B = x_B;
                            idx_near_A = idx_A;
                            idx_near_B = idx_B;
                        else
                            if rand() < 0.3
                                x_goal_A = x_goal;
                                x_goal_B = x_init;
                            else
                                x_goal_A = obj.randomState();
                                x_goal_B = obj.randomState();
                            end
                            [x_near_A, idx_near_A] = obj.findNearestVertex(obj.TreeA, x_goal_A);
                            [x_near_B, idx_near_B] = obj.findNearestVertex(obj.TreeB, x_goal_B);
                        end
                    else
                        x_goal_A = obj.randomState();
                        [x_near_A, idx_near_A] = obj.findNearestVertex(obj.TreeA, x_goal_A);
                        x_goal_B = obj.randomState();
                        [x_near_B, idx_near_B] = obj.findNearestVertex(obj.TreeB, x_goal_B);
                    end
                    
                    if ~isempty(x_near_A)
                        [new_treeA, successA] = obj.extendTree(obj.TreeA, x_near_A, x_goal_A, idx_near_A, treeA_size);
                        if successA
                            obj.TreeA = new_treeA;
                            treeA_size = treeA_size + 1;
                        end
                    end
                    
                    if ~isempty(x_near_B)
                        [new_treeB, successB] = obj.extendTree(obj.TreeB, x_near_B, x_goal_B, idx_near_B, treeB_size);
                        if successB
                            obj.TreeB = new_treeB;
                            treeB_size = treeB_size + 1;
                        end
                    end
                    
                    [x_A, idx_A, x_B, idx_B, dist] = obj.findClosestPair();
                    if ~isempty(x_A) && dist < 0.08
                        fprintf('找到连接点，距离: %.4f\n', dist);
                        success = true;
                        break;
                    end
                catch ME
                    fprintf('迭代 %d 发生错误: %s\n', i_ver, ME.message);
                    continue;
                end
            end
            
            if success
                T_A = obj.retraceTrajectory(obj.TreeA, idx_A);
                T_B = obj.retraceTrajectory(obj.TreeB, idx_B);
                if ~isempty(T_A) && ~isempty(T_B)
                    T_AB = obj.connectTrajectories(T_A, T_B);
                    obj.trajectory = T_AB;
                    try
                        obj.control_torques = obj.computeControlTorques(T_AB);
                        fprintf('轨迹规划成功！轨迹点数: %d\n', size(obj.trajectory, 2));
                    catch ME
                        fprintf('控制扭矩计算失败: %s\n', ME.message);
                        success = false;
                    end
                else
                    fprintf('轨迹回溯失败\n');
                    success = false;
                end
            else
                fprintf('未能找到有效连接，最小距离: %.4f\n', dist);
                obj.trajectory = [];
                obj.control_torques = [];
            end
            
            obj.computation_time = toc(t_start);
            obj.success_flag = success;
            fprintf('总计算时间: %.2f 秒，迭代次数: %d\n', obj.computation_time, obj.iteration_count);
            traj = obj.trajectory;
            control = obj.control_torques;
        end
        
        function [newTree, success] = extendTree(obj, tree, x_near, x_goal, idx_near, current_size)
            newTree = tree;
            success = false;
            direction = x_goal - x_near;
            base_step = 0.005;
            max_step = 0.01;
            dist_to_goal = norm(direction);
            if dist_to_goal > max_step
                step_size = min(max_step, base_step * log(1 + dist_to_goal));
            else
                step_size = dist_to_goal;
            end
            if dist_to_goal > 0
                direction = step_size * direction / dist_to_goal;
            end
            x_new = x_near + direction;
            if obj.checkConstraints(x_new)
                new_vertex = struct('state', x_new, 'parent', idx_near, 'index', current_size + 1);
                newTree = [newTree, new_vertex];
                success = true;
            end
        end
        
        function [x_near, idx_near] = findNearestVertex(obj, tree, x_goal)
            if isempty(tree)
                x_near = [];
                idx_near = [];
                return;
            end
            min_dist = inf;
            idx_near = 1;
            x_near = tree(1).state;
            for i = 1:length(tree)
                dist = obj.calculateDistance(tree(i).state, x_goal);
                if dist < min_dist
                    min_dist = dist;
                    x_near = tree(i).state;
                    idx_near = i;
                end
            end
        end
        
        function [x_A, idx_A, x_B, idx_B, min_dist] = findClosestPair(obj)
            x_A = []; idx_A = []; x_B = []; idx_B = []; min_dist = inf;
            if isempty(obj.TreeA) || isempty(obj.TreeB)
                return;
            end
            max_search = min([1000, length(obj.TreeA), length(obj.TreeB)]);
            if max_search <= 0
                return;
            end
            indices_A = randperm(length(obj.TreeA), min(max_search, length(obj.TreeA)));
            indices_B = randperm(length(obj.TreeB), min(max_search, length(obj.TreeB)));
            for i = indices_A
                for j = indices_B
                    dist = obj.calculateDistance(obj.TreeA(i).state, obj.TreeB(j).state);
                    if dist < min_dist
                        min_dist = dist;
                        x_A = obj.TreeA(i).state;
                        idx_A = i;
                        x_B = obj.TreeB(j).state;
                        idx_B = j;
                    end
                end
            end
        end
        
        function trajectory = retraceTrajectory(obj, tree, idx_end)
            trajectory = [];
            current_idx = idx_end;
            while current_idx > 0
                trajectory = [tree(current_idx).state, trajectory];
                current_idx = tree(current_idx).parent;
            end
        end
        
        function T_AB = connectTrajectories(obj, T_A, T_B)
            T_AB = [T_A, T_B];
        end
        
        function control_torques = computeControlTorques(obj, trajectory)
            if isempty(trajectory) || size(trajectory, 2) < 2
                control_torques = [];
                return;
            end
            n_points = size(trajectory, 2);
            control_torques = zeros(obj.manipulator_dof, n_points);
            total_time = 10;
            dt = total_time / max(1, n_points - 1);
            for k = 1:n_points-1
                try
                    x_current = trajectory(:, k);
                    x_next = trajectory(:, k+1);
                    omega_s = x_current(1);
                    theta_dot = x_current(2:1+obj.manipulator_dof);
                    Theta_s = x_current(2+obj.manipulator_dof);
                    theta = x_current(3+obj.manipulator_dof:end);
                    omega_s_next = x_next(1);
                    theta_dot_next = x_next(2:1+obj.manipulator_dof);
                    theta_next = x_next(3+obj.manipulator_dof:end);
                    omega_dot = (omega_s_next - omega_s) / dt;
                    theta_ddot = (theta_dot_next - theta_dot) / dt;
                    q_p = [Theta_s; theta];
                    M = obj.computeMassMatrix(q_p);
                    C = obj.computeCoriolisMatrix(x_current);
                    q = [0; 0; Theta_s; theta];
                    q_dot = [0; 0; omega_s; theta_dot];
                    q_ddot = [0; 0; omega_dot; theta_ddot];
                    Q = M * q_ddot + C * q_dot;
                    control_torques(:, k) = Q(3+1:3+obj.manipulator_dof);
                catch ME
                    fprintf('控制扭矩计算错误（点%d）: %s\n', k, ME.message);
                    control_torques(:, k) = zeros(obj.manipulator_dof, 1);
                end
            end
            control_torques(:, end) = zeros(obj.manipulator_dof, 1);
            control_torques = obj.smoothControlTorques(control_torques);
        end
        
        function M = computeMassMatrix(obj, q_p)
            Theta_s = q_p(1);
            theta = q_p(2:end);
            n = obj.manipulator_dof;
            dim = 3 + n;
            M = zeros(dim, dim);
            M(1:2, 1:2) = obj.satellite_mass * eye(2);
            M(3, 3) = obj.satellite_inertia;
            for i = 1:n
                link_mass = obj.link_masses(min(i, length(obj.link_masses)));
                M(3+i, 3+i) = 0.1 + 0.05*i;
            end
            J = obj.computeManipulatorJacobian(theta, Theta_s);
            for i = 1:n
                for j = 1:n
                    coupling_term = J(:, i)' * J(:, j) * obj.link_masses(min(i, length(obj.link_masses)));
                    M(3+i, 3+j) = M(3+i, 3+j) + coupling_term;
                end
            end
            if any(isnan(M(:))) || any(isinf(M(:)))
                warning('质量矩阵包含NaN或Inf值');
                M = eye(dim);
            end
            M = (M + M') / 2;
            min_eig = min(eig(M));
            if min_eig <= 0
                M = M + (abs(min_eig) + 0.1) * eye(dim);
            end
        end
        
        function C = computeCoriolisMatrix(obj, x)
            n = obj.manipulator_dof;
            dim = 3 + n;
            C = zeros(dim, dim);
            C(1:3, 1:3) = zeros(3,3);
            for i = 4:dim
                for j = 4:dim
                    C(i, j) = 0.01 * randn();
                end
            end
        end
        
        function J = computeManipulatorJacobian(obj, theta, Theta_s)
            n = obj.manipulator_dof;
            J = zeros(2, n);
            for i = 1:n
                cumulative_angle = Theta_s;
                for j = 1:i
                    cumulative_angle = cumulative_angle + theta(j);
                end
                J(1, i) = -sum(obj.link_lengths(i:end)) * sin(cumulative_angle);
                J(2, i) = sum(obj.link_lengths(i:end)) * cos(cumulative_angle);
            end
        end
        
        function smoothed = smoothControlTorques(obj, torques)
            smoothed = torques;
        end
        
        function d = calculateDistance(obj, x1, x2)
            omega_s1 = x1(1); 
            theta_dot1 = x1(2:1+obj.manipulator_dof);
            Theta_s1 = x1(2+obj.manipulator_dof);
            theta1 = x1(3+obj.manipulator_dof:end);
            omega_s2 = x2(1); 
            theta_dot2 = x2(2:1+obj.manipulator_dof);
            Theta_s2 = x2(2+obj.manipulator_dof);
            theta2 = x2(3+obj.manipulator_dof:end);
            delta_omega_s = omega_s1 - omega_s2;
            delta_theta_dot = theta_dot1 - theta_dot2;
            delta_Theta_s = Theta_s1 - Theta_s2;
            delta_theta = theta1 - theta2;
            if abs(delta_Theta_s) > pi
                delta_Theta_s = 2*pi - abs(delta_Theta_s);
            end
            d = obj.zeta(1) * norm(delta_omega_s) + ...
                obj.zeta(2) * norm(delta_theta_dot) + ...
                obj.zeta(3) * norm(delta_Theta_s) + ...
                obj.zeta(4) * norm(delta_theta);
        end
        
        function isValid = checkConstraints(obj, x)
            isValid = obj.checkJointLimits(x) && obj.checkCollisions(x);
        end
        
        function isValid = checkJointLimits(obj, x)
            theta_start_idx = 3 + obj.manipulator_dof;
            theta = x(theta_start_idx:end);
            isValid = true;
            for i = 1:obj.manipulator_dof
                if theta(i) < obj.joint_limits(i,1) || theta(i) > obj.joint_limits(i,2)
                    isValid = false;
                    return;
                end
            end
        end
        
        function isCollision = checkCollisions(obj, x)
            isCollision = false;
            if isempty(obj.obstacles)
                return;
            end
            joint_positions = obj.computeForwardKinematics(x);
            for link_idx = 1:obj.manipulator_dof
                start_joint = joint_positions(:, link_idx);
                end_joint = joint_positions(:, link_idx + 1);
                for obs_idx = 1:length(obj.obstacles)
                    obstacle = obj.obstacles(obs_idx);
                    if obj.checkLinkObstacleCollision(start_joint, end_joint, obstacle)
                        isCollision = true;
                        return;
                    end
                end
            end
            end_effector_pos = joint_positions(:, end);
            for obs_idx = 1:length(obj.obstacles)
                obstacle = obj.obstacles(obs_idx);
                if obj.checkPointObstacleCollision(end_effector_pos, obstacle)
                    isCollision = true;
                    return;
                end
            end
        end
        
        function joint_positions = computeForwardKinematics(obj, x)
            Theta_s = x(2 + obj.manipulator_dof);
            theta = x(3 + obj.manipulator_dof:end);
            base_pos = [0; 0];
            base_orientation = Theta_s;
            joint_positions = zeros(2, obj.manipulator_dof + 1);
            joint_positions(:, 1) = base_pos;
            current_angle = base_orientation;
            current_pos = base_pos;
            for i = 1:obj.manipulator_dof
                current_angle = current_angle + theta(i);
                current_pos = current_pos + obj.link_lengths(i) * [cos(current_angle); sin(current_angle)];
                joint_positions(:, i+1) = current_pos;
            end
        end
        
        function isCollide = checkLinkObstacleCollision(obj, start_point, end_point, obstacle)
            isCollide = false;
            for k = 0:obj.collision_check_points
                t = k / obj.collision_check_points;
                point = start_point + t * (end_point - start_point);
                if obj.checkPointObstacleCollision(point, obstacle)
                    isCollide = true;
                    return;
                end
            end
        end
        
        function isCollide = checkPointObstacleCollision(obj, point, obstacle)
            isCollide = false;
            switch obstacle.type
                case 'circle'
                    distance = norm(point - obstacle.center);
                    isCollide = distance < (obstacle.radius + obj.safety_margin);
                case 'rectangle'
                    x_in_range = point(1) >= (obstacle.x_min - obj.safety_margin) && ...
                                point(1) <= (obstacle.x_max + obj.safety_margin);
                    y_in_range = point(2) >= (obstacle.y_min - obj.safety_margin) && ...
                                point(2) <= (obstacle.y_max + obj.safety_margin);
                    isCollide = x_in_range && y_in_range;
                case 'polygon'
                    vertices = obstacle.vertices;
                    n_vertices = size(vertices, 2);
                    is_inside = false;
                    j = n_vertices;
                    for i = 1:n_vertices
                        if ((vertices(2,i) > point(2)) ~= (vertices(2,j) > point(2))) && ...
                           (point(1) < (vertices(1,j) - vertices(1,i)) * (point(2) - vertices(2,i)) / ...
                           (vertices(2,j) - vertices(2,i)) + vertices(1,i))
                            is_inside = ~is_inside;
                        end
                        j = i;
                    end
                    isCollide = is_inside;
            end
        end
    end
end

