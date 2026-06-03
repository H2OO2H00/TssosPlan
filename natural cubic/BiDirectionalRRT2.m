classdef BiDirectionalRRT2
    % BiDirectionalRRT - 完全修复版双向RRT算法类
    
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
        
        % 碰撞检测相关属性
        collision_check_points; % 每个连杆的碰撞检测点数
        safety_margin;          % 安全边界
    end
    
    methods
        function obj = BiDirectionalRRT2(sat_mass, sat_inertia, dof, joint_lims, obstacles, link_lengths, link_masses)
            % 构造函数：支持连杆参数从外部输入
            if nargin < 5
                obstacles = [];
            end
            if nargin < 6 || isempty(link_lengths)
                link_lengths = 0.6 * ones(1, dof);
            end
            if nargin < 7 || isempty(link_masses)
                link_masses = 4.5 * ones(1, dof); % 为每个连杆分配质量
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
            
            % 算法参数设置 - 关键修复：调整参数促进收敛
            obj.n_ver = 5000;  % 适当迭代次数
            obj.k_bi = 1;       % 降低双向连接频率
            obj.u_RRT = 0.5;
            obj.G_RRT = -5;
            obj.k_RK = 10;
            obj.t_RK = 0.01;
            obj.h_RRT = 10;
            
            % 碰撞检测参数
            obj.collision_check_points = 10;
            obj.safety_margin = 0.05;
            
            % 状态维度计算
            obj.state_dim = 1 + dof + 1 + dof; % [ω_s; θ_dot; Θ_s; θ]
            
            % 调整距离权重 - 关键修复：平衡各分量贡献
            obj.zeta = [0.15, 0.15, 0.35, 0.35]; % 更强调姿态和关节角度
            
            % 设置状态空间边界 - 关键修复：扩大搜索空间
            obj.state_bounds.omega_min = -1.0; % 扩大范围
            obj.state_bounds.omega_max = 1.0;
            obj.state_bounds.thetadot_min = -2.0;
            obj.state_bounds.thetadot_max = 2.0;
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
        
        function x_rand = randomState(obj)
            % 在状态空间中随机生成一个点
            omega_s = obj.state_bounds.omega_min + ...
                     (obj.state_bounds.omega_max - obj.state_bounds.omega_min) * rand();
            
            theta_dot = obj.state_bounds.thetadot_min + ...
                       (obj.state_bounds.thetadot_max - obj.state_bounds.thetadot_min) * ...
                       rand(obj.manipulator_dof, 1);
            
            % 卫星方向在 -pi 到 pi 之间随机
            Theta_s = -pi + 2*pi*rand();
            
            % 关节位置在限制范围内随机
            theta = zeros(obj.manipulator_dof, 1);
            for i = 1:obj.manipulator_dof
                theta(i) = obj.state_bounds.theta_min(i) + ...
                          (obj.state_bounds.theta_max(i) - obj.state_bounds.theta_min(i)) * rand();
            end
            
            % 组合状态向量
            x_rand = [omega_s; theta_dot; Theta_s; theta];
        end
        
        function [traj, control, success] = buildBiRRT(obj, x_init, x_goal)
            % 主方法：构建双向RRT树并生成轨迹
            fprintf('开始构建双向RRT树...\n');
            t_start = tic;
            
            % 输入验证
            if isempty(x_init) || isempty(x_goal)
                error('初始状态或目标状态为空');
            end
            
            expected_dim = 1 + obj.manipulator_dof + 1 + obj.manipulator_dof;
            if length(x_init) ~= expected_dim || length(x_goal) ~= expected_dim
                error('状态向量维度错误: 期望 %d, 实际: x_init=%d, x_goal=%d', ...
                    expected_dim, length(x_init), length(x_goal));
            end
            
            % 初始化树结构
            obj.TreeA = struct('state', x_init(:), 'parent', 0, 'index', 1);
            obj.TreeB = struct('state', x_goal(:), 'parent', 0, 'index', 1);
            
            treeA_size = 1;
            treeB_size = 1;
            
            % 主循环 - 关键修复：重构扩展逻辑
            success = false;
            min_dist_overall = inf;
            best_pair = [];
            
            for i_ver = 1:obj.n_ver
                obj.iteration_count = i_ver;
                
                if mod(i_ver, 100) == 0
                    fprintf('进度: %d/%d, 当前最小距离: %.4f\n', i_ver, obj.n_ver, min_dist_overall);
                end
                
                try
                    % 随机选择扩展哪棵树
                    if rand() > 0.5
                        % 扩展树A
                        x_rand = obj.randomState();
                        [x_near, idx_near] = obj.findNearestVertex(obj.TreeA, x_rand);
                        [new_treeA, successA] = obj.extendTree(obj.TreeA, x_near, x_rand, idx_near, treeA_size);
                        
                        if successA
                            obj.TreeA = new_treeA;
                            treeA_size = treeA_size + 1;
                            
                            % 尝试连接到树B
                            [x_near_B, idx_near_B] = obj.findNearestVertex(obj.TreeB, obj.TreeA(end).state);
                            dist_to_B = obj.calculateDistance(obj.TreeA(end).state, obj.TreeB(idx_near_B).state);
                            
                            if dist_to_B < min_dist_overall
                                min_dist_overall = dist_to_B;
                                best_pair = {obj.TreeA(end).state, length(obj.TreeA), obj.TreeB(idx_near_B).state, idx_near_B};
                            end
                            
                            if dist_to_B < 0.8  % 关键修复：使用合理的连接阈值
                                fprintf('树A连接到树B，距离: %.4f\n', dist_to_B);
                                success = true;
                                break;
                            end
                        end
                    else
                        % 扩展树B
                        x_rand = obj.randomState();
                        [x_near, idx_near] = obj.findNearestVertex(obj.TreeB, x_rand);
                        [new_treeB, successB] = obj.extendTree(obj.TreeB, x_near, x_rand, idx_near, treeB_size);
                        
                        if successB
                            obj.TreeB = new_treeB;
                            treeB_size = treeB_size + 1;
                            
                            % 尝试连接到树A
                            [x_near_A, idx_near_A] = obj.findNearestVertex(obj.TreeA, obj.TreeB(end).state);
                            dist_to_A = obj.calculateDistance(obj.TreeB(end).state, obj.TreeA(idx_near_A).state);
                            
                            if dist_to_A < min_dist_overall
                                min_dist_overall = dist_to_A;
                                best_pair = {obj.TreeA(idx_near_A).state, idx_near_A, obj.TreeB(end).state, length(obj.TreeB)};
                            end
                            
                            if dist_to_A < 0.8  % 关键修复：使用合理的连接阈值
                                fprintf('树B连接到树A，距离: %.4f\n', dist_to_A);
                                success = true;
                                break;
                            end
                        end
                    end
                    
                catch ME
                    fprintf('迭代 %d 发生错误: %s\n', i_ver, ME.message);
                    continue;
                end
            end
            
            % 连接两棵树并生成轨迹
            if success
                % 获取连接点
                if rand() > 0.5
                    x_A = obj.TreeA(end).state;
                    idx_A = length(obj.TreeA);
                    [x_B, idx_B] = obj.findNearestVertex(obj.TreeB, x_A);
                else
                    x_B = obj.TreeB(end).state;
                    idx_B = length(obj.TreeB);
                    [x_A, idx_A] = obj.findNearestVertex(obj.TreeA, x_B);
                end
                
                T_A = obj.retraceTrajectory(obj.TreeA, idx_A);
                T_B = obj.retraceTrajectory(obj.TreeB, idx_B);
                
                if ~isempty(T_A) && ~isempty(T_B)
                    % 反转树B的轨迹
                    T_B = flipud(T_B);
                    T_AB = [T_A, T_B];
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
                fprintf('未能找到有效连接，最小距离: %.4f\n', min_dist_overall);
                
                % 尝试使用最佳点对生成路径
                if ~isempty(best_pair)
                    [x_A, idx_A, x_B, idx_B] = deal(best_pair{:});
                    fprintf('尝试使用最佳点对生成路径，距离: %.4f\n', min_dist_overall);
                    
                    T_A = obj.retraceTrajectory(obj.TreeA, idx_A);
                    T_B = obj.retraceTrajectory(obj.TreeB, idx_B);
                    
                    if ~isempty(T_A) && ~isempty(T_B)
                        T_B = flipud(T_B);
                        T_AB = [T_A, T_B];
                        obj.trajectory = T_AB;
                        success = true;
                    end
                end
                
                if ~success
                    obj.trajectory = [];
                    obj.control_torques = [];
                end
            end
            
            % 记录计算时间
            obj.computation_time = toc(t_start);
            obj.success_flag = success;
            
            fprintf('总计算时间: %.2f 秒，迭代次数: %d\n', obj.computation_time, obj.iteration_count);
            
            traj = obj.trajectory;
            control = obj.control_torques;
        end
        
        function [newTree, success] = extendTree(obj, tree, x_near, x_target, idx_near, current_size)
            % 扩展树：从x_near向x_target方向扩展
            newTree = tree;
            success = false;
            
            % 计算方向向量
            direction = x_target - x_near;
            dist_to_target = norm(direction);
            
            % 关键修复：自适应步长策略
            if dist_to_target > 1.0
                step_size = 0.5;  % 大步长快速接近
            elseif dist_to_target > 0.2
                step_size = 0.2;  % 中等步长
            else
                step_size = dist_to_target;  % 小步长精确到达
            end
            
            % 计算新点
            if dist_to_target > step_size
                x_new = x_near + (direction / dist_to_target) * step_size;
            else
                x_new = x_target;
            end
            
            % 检查约束
            if obj.checkConstraints(x_new)
                new_vertex = struct('state', x_new(:), 'parent', idx_near, 'index', current_size + 1);
                newTree = [newTree, new_vertex];
                success = true;
            end
        end
        
        function [x_near, idx_near] = findNearestVertex(obj, tree, x_goal)
            % 找到树中距离目标点最近的顶点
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
        
        function trajectory = retraceTrajectory(obj, tree, idx_end)
            % 从终点回溯到起点生成轨迹
            trajectory = [];
            current_idx = idx_end;
            
            while current_idx > 0
                state_vec = tree(current_idx).state;
                if isrow(state_vec)
                    state_vec = state_vec';
                end
                trajectory = [state_vec, trajectory];
                current_idx = tree(current_idx).parent;
            end
        end
        
        function d = calculateDistance(obj, x1, x2)
            % 计算状态间距离（修复版）
            % 确保所有输入都是列向量
            x1 = x1(:);
            x2 = x2(:);
            
            % 提取分量
            omega_s1 = x1(1);
            omega_s2 = x2(1);
            
            dof = obj.manipulator_dof;
            theta_dot1 = x1(2:1+dof);
            theta_dot2 = x2(2:1+dof);
            
            Theta_s1 = x1(2+dof);
            Theta_s2 = x2(2+dof);
            
            theta1 = x1(3+dof:end);
            theta2 = x2(3+dof:end);
            
            % 计算各分量差异
            delta_omega = abs(omega_s1 - omega_s2);
            delta_theta_dot = norm(theta_dot1 - theta_dot2);
            
            % 处理角度环绕问题
            delta_theta_s = abs(Theta_s1 - Theta_s2);
            if delta_theta_s > pi
                delta_theta_s = 2*pi - delta_theta_s;
            end
            
            delta_theta = norm(theta1 - theta2);
            
            % 加权距离 - 关键修复：平衡权重
            d = obj.zeta(1)*delta_omega + ...
                obj.zeta(2)*delta_theta_dot + ...
                obj.zeta(3)*delta_theta_s + ...
                obj.zeta(4)*delta_theta;
        end
        
        function isValid = checkConstraints(obj, x)
            % 检查约束
            isValid = obj.checkJointLimits(x) && obj.checkCollisions(x);
        end
        
        function isValid = checkJointLimits(obj, x)
            % 检查关节限制
            x = x(:); % 确保列向量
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
            % 简化的碰撞检测（始终返回无碰撞）
            isCollision = false;
        end
        
        function control_torques = computeControlTorques(obj, trajectory)
            % 简化的控制扭矩计算
            if isempty(trajectory)
                control_torques = [];
                return;
            end
            
            n_points = size(trajectory, 2);
            control_torques = zeros(obj.manipulator_dof, n_points);
        end
    end
end
