classdef SpaceRobotPlanner3D_limit < handle
    % SpaceRobotPlanner3D (With Joint Limits & Multiple Obstacles)
    % 支持多个球形障碍物，每一行定义一个障碍物
    
    properties
        % --- 1. 系统参数 ---
        Sys = struct('dim_base', [0.5, 0.4, 0.3], ... % 基座长宽高
                     'link_lengths', [0.5, 0.5, 0.5]); % 3段臂长
                  
        % --- 2. 障碍物定义 [x_center, y_center, z_center, radius] ---
        % 修改为 N x 4 矩阵，每一行是一个球体
        Obstacle = [
            1.0,  0.0,  0.0, 0.5;   % 障碍物 1
            2,  -0.8,  -1.5, 0.5;   % 障碍物 2 (示例：上方的小障碍物)
           -0.2, -0.5,  0.2, 0.25   % 障碍物 3 (示例：旁边的小障碍物)
        ];
        
        % --- 关节限位 [Min, Max] (单位: rad) ---
        JointLimits = [
            -deg2rad(170), deg2rad(170); 
            -deg2rad(120), deg2rad(120); 
            -deg2rad(170), deg2rad(170)
        ];
        
        % --- 3. 状态定义 [x, y, z, roll, pitch, yaw, q1, q2, q3] ---
        Q_Start
        Q_Goal
        
        % --- 4. 算法参数 ---
        Params = struct('step_size', 0.2, ... 
                        'max_iter', 8000, ...
                        'map_limits', [-1.5, 2.5; -1.5, 1.5; -1.5, 1.5], ... % 稍微扩大地图范围以适应更多障碍物
                        'weights', [1, 1, 1, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3]); 
        
        % --- 5. 内部状态 ---
        TreeStart
        TreeGoal
        FinalPath = [];
        IsPathFound = false;
    end
    
    methods
        function obj = SpaceRobotPlanner3D_limit()
            % 构造函数
            obj.Q_Start = [-0.5, 0, 0,  0,deg2rad(90),0,  0.0, 0.0, 0.0]; 
            obj.Q_Goal  = [2.0, 0.0, 0.0,  0, 0, 0, - 0.5, 0.5, 1.0];
            
            obj.initTrees();
            
            disp('Checking Start/Goal validity (Including Limits & Multi-Obstacles)...');
            if obj.checkCollisionDebug(obj.Q_Start, 'Start')
                error('FATAL: Start configuration is invalid (Collision or Limit Violation)!');
            end
            if obj.checkCollisionDebug(obj.Q_Goal, 'Goal')
                error('FATAL: Goal configuration is invalid (Collision or Limit Violation)!');
            end
            disp('Configuration valid. Planner ready.');
        end
        
        function initTrees(obj)
            obj.TreeStart = struct('q', obj.Q_Start, 'parent', 0);
            obj.TreeGoal  = struct('q', obj.Q_Goal, 'parent', 0);
            obj.FinalPath = [];
            obj.IsPathFound = false;
        end
        
        function success = plan(obj)
            figure(1); clf; hold on; grid on; axis equal; view(3);
            xlim(obj.Params.map_limits(1,:)); 
            ylim(obj.Params.map_limits(2,:));
            zlim(obj.Params.map_limits(3,:));
            
            obj.drawObstacle(); % 绘制所有障碍物
            obj.plotRobot(obj.Q_Start, 'g', 0.1);
            obj.plotRobot(obj.Q_Goal, 'r', 0.1);
            title('3D Bi-directional RRT (Multi-Obstacles)');
            xlabel('X'); ylabel('Y'); zlabel('Z');
            
            tree_flag = 0; 
            tic;
            
            for i = 1:obj.Params.max_iter
                % 1. 采样
                if rand < 0.1
                    if tree_flag == 0, q_rand = obj.Q_Goal; else, q_rand = obj.Q_Start; end
                else
                    q_rand = zeros(1, 9);
                    for k=1:3 % XYZ
                        q_rand(k) = obj.Params.map_limits(k,1) + range(obj.Params.map_limits(k,:)) * rand;
                    end
                    q_rand(4:6) = (rand(1,3) * 2 * pi) - pi; % RPY
                    
                    % Joints (在限位内采样)
                    for k=1:3
                        j_min = obj.JointLimits(k, 1);
                        j_max = obj.JointLimits(k, 2);
                        q_rand(6+k) = j_min + (j_max - j_min) * rand;
                    end
                end
                
                % 2. 双向扩展
                if tree_flag == 0
                    [obj.TreeStart, q_new, s1] = obj.extend(obj.TreeStart, q_rand);
                    if s1 ~= 0
                        [obj.TreeGoal, ~, s2] = obj.connect(obj.TreeGoal, q_new);
                        if s2 == 1, obj.constructPath(true); break; end
                    end
                else
                    [obj.TreeGoal, q_new, s1] = obj.extend(obj.TreeGoal, q_rand);
                    if s1 ~= 0
                        [obj.TreeStart, ~, s2] = obj.connect(obj.TreeStart, q_new);
                        if s2 == 1, obj.constructPath(false); break; end
                    end
                end
                
                tree_flag = ~tree_flag;
                
                if mod(i, 500) == 0
                    fprintf('Iter: %d | Nodes: %d / %d\n', i, size(obj.TreeStart.q,1), size(obj.TreeGoal.q,1));
                    drawnow limitrate;
                end
            end
            
            time_spent = toc;
            success = obj.IsPathFound;
            
            if success
                fprintf('SUCCESS! Path found in %.2f seconds (Iter: %d).\n', time_spent, i);
            else
                fprintf('FAILED. Max iterations (%d) reached.\n', obj.Params.max_iter);
            end
        end
        
        function animate(obj)
            if ~obj.IsPathFound, warning('No path found.'); return; end
            
            figure(2); clf; hold on; grid on; axis equal; view(3);
            xlim(obj.Params.map_limits(1,:)); 
            ylim(obj.Params.map_limits(2,:));
            zlim(obj.Params.map_limits(3,:));
            xlabel('X'); ylabel('Y'); zlabel('Z');
            
            obj.drawObstacle(); % 绘制所有障碍物
            title('Trajectory Animation');
            
            path = obj.FinalPath;
            
            h_base = patch('Vertices', [], 'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8], ...
                           'FaceColor', [0.6 0.6 1], 'FaceAlpha', 0.8);
            h_arm = plot3([],[],[], 'k-o', 'LineWidth', 3, 'MarkerFaceColor','k', 'MarkerSize', 4);
            
            len = size(path,1);
            step = max(1, floor(len/100));
            
            for i = 1:step:len
                q = path(i,:);
                [T_base, joints] = obj.getKinematics(q);
                base_verts = obj.getBoxVertices(q(1:3), T_base(1:3,1:3), obj.Sys.dim_base);
                set(h_base, 'Vertices', base_verts);
                arm_points = [q(1:3); joints];
                set(h_arm, 'XData', arm_points(:,1), 'YData', arm_points(:,2), 'ZData', arm_points(:,3));
                drawnow;
            end
            obj.plotRobot(path(end,:), 'g', 0.5);
        end
        
        function exportData(obj, filename)
            if ~obj.IsPathFound
                warning('Cannot export: No path found!');
                return;
            end
            fprintf('Exporting path data to %s ...\n', filename);
            rrt_path = obj.FinalPath;
            obs_info = obj.Obstacle; % 现在是 N x 4 矩阵
            sys_dim = obj.Sys.dim_base;
            link_len = obj.Sys.link_lengths;
            save(filename, 'rrt_path', 'obs_info', 'sys_dim', 'link_len', '-v7');
            fprintf('Done.\n');
        end
    end
    
    % =====================================================================
    % RRT Logic (Protected)
    % =====================================================================
    methods (Access = protected)
        
        function constructPath(obj, ~)
            % 回溯两棵树，拼接路径
            idx_s = size(obj.TreeStart.q, 1);
            idx_g = size(obj.TreeGoal.q, 1);
            
            path1 = []; curr = idx_s;
            while curr ~= 0
                path1 = [obj.TreeStart.q(curr, :); path1];
                curr = obj.TreeStart.parent(curr);
            end
            
            path2 = []; curr = idx_g;
            while curr ~= 0
                path2 = [path2; obj.TreeGoal.q(curr, :)];
                curr = obj.TreeGoal.parent(curr);
            end
            
            obj.FinalPath = [path1; path2];
            obj.IsPathFound = true;
        end

        function [tree, q_new, status] = extend(obj, tree, q_tgt)
            status = 0; 
            [idx, q_near] = obj.nearestNeighbor(tree, q_tgt);
            [q_new, valid] = obj.steer(q_near, q_tgt);
            
            if valid
                tree.q = [tree.q; q_new];
                tree.parent = [tree.parent; idx];
                
                % 可视化扩展边 (太慢可注释掉)
                % plot3([q_near(1), q_new(1)], [q_near(2), q_new(2)], [q_near(3), q_new(3)], ...
                %       'Color', [0.8 0.8 0.8 0.3]);
                
                if obj.distWeighted(q_new, q_tgt) < 1e-2
                    status = 2;
                else
                    status = 1;
                end
            end
        end
        
        function [tree, q_final, status] = connect(obj, tree, q_tgt)
            q_final = []; status = 0;
            while true
                [tree, q_new, s] = obj.extend(tree, q_tgt);
                if s == 0, return; end
                if s == 2, q_final = q_new; status = 1; return; end
            end
        end
        
        function [q_new, valid] = steer(obj, q_from, q_to)
            step = obj.Params.step_size;
            vec = q_to - q_from;
            vec(4:6) = obj.angDiffVecBatch(vec(4:6)); 
            
            dst = norm(vec .* obj.Params.weights); 
            
            if dst > step
                 scale = step / dst;
                 q_new = q_from + vec * scale;
            else
                q_new = q_to;
            end
            
            valid = true;
            steps_check = 5;
            for k=1:steps_check
                q_check = q_from + (q_new - q_from) * (k/steps_check);
                if obj.checkCollision(q_check)
                    valid = false; return;
                end
            end
        end
        
        function [idx, q_near] = nearestNeighbor(obj, tree, q_samp)
            n = size(tree.q, 1);
            diff = tree.q - repmat(q_samp, n, 1);
            diff(:, 4:6) = SpaceRobotPlanner3D.angDiffVecBatch(diff(:, 4:6));
            w = obj.Params.weights;
            dists = sum((diff .* repmat(w, n, 1)).^2, 2);
            [~, idx] = min(dists);
            q_near = tree.q(idx, :);
        end
        
        function d = distWeighted(obj, q1, q2)
            diff = q1 - q2;
            diff(4:6) = SpaceRobotPlanner3D.angDiffVecBatch(diff(4:6));
            d = norm(diff .* obj.Params.weights);
        end
    end
    
    % =====================================================================
    % Geometry & Collision (3D) [Fixed for Multi-Obstacles]
    % =====================================================================
    methods (Access = protected)
        function hit = checkCollision(obj, q)
            % 1. 关节限位检查
            joints_q = q(7:9);
            for k = 1:3
                if joints_q(k) < obj.JointLimits(k, 1) || joints_q(k) > obj.JointLimits(k, 2)
                    hit = true; return;
                end
            end
            
            % 2. 几何碰撞 (遍历所有障碍物)
            hit = false;
            
            % 准备机器人的几何信息 (只算一次)
            [T_base, joints] = obj.getKinematics(q);
            base_pos = q(1:3);
            base_verts = obj.getBoxVertices(base_pos, T_base(1:3,1:3), obj.Sys.dim_base);
            points = [base_pos; joints];
            
            num_obs = size(obj.Obstacle, 1);
            
            % --- 开始遍历每一个障碍物 ---
            for k_obs = 1:num_obs
                obs_center = obj.Obstacle(k_obs, 1:3);
                obs_radius = obj.Obstacle(k_obs, 4);
                check_radius = obs_radius + 0.05; % 安全裕量
                
                % A. 检查基座中心
                if norm(base_pos - obs_center) <= check_radius
                    hit = true; return; 
                end
                
                % B. 检查基座 8 个角点
                for k=1:8
                    if norm(base_verts(k,:) - obs_center) <= check_radius
                        hit = true; return; 
                    end
                end
                
                % C. 检查连杆采样点
                for i = 1:size(points,1)-1
                    p1 = points(i,:); p2 = points(i+1,:);
                    vec = p2 - p1; len = norm(vec);
                    if len < 1e-3, continue; end
                    
                    samples = ceil(len / 0.1); % 每0.1m采一个样
                    for j = 0:samples
                        pt = p1 + vec * (j/samples);
                        if norm(pt - obs_center) <= check_radius
                            hit = true; return; 
                        end
                    end
                end
            end
        end

        function hit = checkCollisionDebug(obj, q, name)
            hit = obj.checkCollision(q);
            if hit
                joints_q = q(7:9);
                limit_hit = false;
                for k=1:3
                     if joints_q(k) < obj.JointLimits(k, 1) || joints_q(k) > obj.JointLimits(k, 2)
                          fprintf('Debug: %s violated Joint %d Limit (Val: %.2f)\n', name, k, joints_q(k));
                          limit_hit = true;
                     end
                end
                if ~limit_hit
                    fprintf('Debug: %s is colliding with an obstacle.\n', name);
                end
            end
        end
        
        function [T_base, joints] = getKinematics(obj, q)
            pos = q(1:3); rot = q(4:6); angles = q(7:9);
            lens = obj.Sys.link_lengths;
            R_base = SpaceRobotPlanner3D.eul2rotm(rot);
            T_base = eye(4); T_base(1:3,1:3) = R_base; T_base(1:3,4) = pos';
            p_j1_local = [obj.Sys.dim_base(1)/2; 0; 0]; 
            p_j1 = (T_base * [p_j1_local; 1])'; p_j1 = p_j1(1:3);
            vec1 = (R_base * SpaceRobotPlanner3D.eul2rotm([0,0,angles(1)]) * [lens(1);0;0])';
            p_j2 = p_j1 + vec1;
            R_2 = R_base * SpaceRobotPlanner3D.eul2rotm([0,0,angles(1)]) * SpaceRobotPlanner3D.eul2rotm([0,angles(2),0]);
            vec2 = (R_2 * [lens(2);0;0])';
            p_j3 = p_j2 + vec2;
            R_3 = R_2 * SpaceRobotPlanner3D.eul2rotm([0,angles(3),0]);
            vec3 = (R_3 * [lens(3);0;0])';
            p_ee = p_j3 + vec3;
            joints = [p_j1; p_j2; p_j3; p_ee];
        end
        
        function verts = getBoxVertices(~, center, R, dims)
            dx = dims(1)/2; dy = dims(2)/2; dz = dims(3)/2;
            local_verts = [-dx,-dy,-dz; dx,-dy,-dz; dx,dy,-dz; -dx,dy,-dz; ...
                           -dx,-dy,dz; dx,-dy,dz; dx,dy,dz; -dx,dy,dz]'; 
            verts = (center' + R * local_verts)';
        end

        function plotRobot(obj, q, color, alpha)
            [T_base, joints] = obj.getKinematics(q);
            verts = obj.getBoxVertices(q(1:3), T_base(1:3,1:3), obj.Sys.dim_base);
            faces = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
            patch('Vertices', verts, 'Faces', faces, 'FaceColor', color, 'FaceAlpha', alpha, 'EdgeColor', 'k');
            pts = [q(1:3); joints];
            plot3(pts(:,1), pts(:,2), pts(:,3), 'k-o', 'LineWidth', 2, 'MarkerFaceColor', color);
        end
        
        function drawObstacle(obj)
            % 遍历并绘制所有障碍物
            [x, y, z] = sphere(20);
            num_obs = size(obj.Obstacle, 1);
            for k = 1:num_obs
                c = obj.Obstacle(k, 1:3);
                r = obj.Obstacle(k, 4);
                surf(x*r + c(1), y*r + c(2), z*r + c(3), 'FaceColor', [0.8 0.2 0.2], ...
                     'FaceAlpha', 0.5, 'EdgeColor', 'none', 'FaceLighting', 'gouraud');
            end
            light('Position', [1 1 1]);
        end
    end
    
    methods (Static)
        function out = angDiffVecBatch(v)
            out = mod(v + pi, 2*pi) - pi;
        end
        function R = eul2rotm(rpy)
            cx = cos(rpy(1)); sx = sin(rpy(1));
            cy = cos(rpy(2)); sy = sin(rpy(2));
            cz = cos(rpy(3)); sz = sin(rpy(3));
            Rx = [1 0 0; 0 cx -sx; 0 sx cx];
            Ry = [cy 0 sy; 0 1 0; -sy 0 cy];
            Rz = [cz -sz 0; sz cz 0; 0 0 1];
            R = Rz * Ry * Rx;
        end
    end
end