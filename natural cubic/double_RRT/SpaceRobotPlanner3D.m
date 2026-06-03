classdef SpaceRobotPlanner3D < handle
    % SpaceRobotPlanner3D
    % 实现基于 Bi-RRT 的 3D 空间机器人（6自由度漂浮基座 + 3自由度机械臂）路径规划
    
    properties
        % --- 1. 系统参数 ---
        Sys = struct('dim_base', [0.5, 0.4, 0.3], ... % 基座长宽高
                     'link_lengths', [0.6, 0.6, 0.5]); % 3段臂长
                 
        % --- 2. 障碍物 [x_center, y_center, z_center, radius] ---
        % 一个悬浮在中间的球
       Obstacle = [1.0, 0.0, 0.0, 0.3];
        
        % --- 3. 状态定义 [x, y, z, roll, pitch, yaw, q1, q2, q3] (9 DOFs) ---
        Q_Start
        Q_Goal
        
        % --- 4. 算法参数 ---
        Params = struct('step_size', 0.3, ... % 3D空间步长稍微加大
                        'max_iter', 8000, ...
                        'map_limits', [-1.0, 3.0; -1.5, 1.5; -1.5, 1.5], ... % XYZ范围
                        'weights', [1, 1, 1, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3]); % 距离权重
        
        % --- 5. 内部状态 ---
        TreeStart
        TreeGoal
        FinalPath = [];
        IsPathFound = false;
    end
    
    methods
        function obj = SpaceRobotPlanner3D()
            % 构造函数
            
            % 初始化起点和终点
            % Start: 原点，手臂折叠
            obj.Q_Start = [0, 0, 0,  0,0,0,  0.5, -2.0, 0.5]; 
            % Goal: 移动到前方，基座旋转，手臂伸展
            obj.Q_Goal  = [2.0, 0.0, 0.0,  0, deg2rad(30), deg2rad(45),  0.0, -0.5, 0.0];
            
            obj.initTrees();
            
            disp('Checking Start/Goal validity (3D)...');
            if obj.checkCollisionDebug(obj.Q_Start, 'Start')
                error('FATAL: Start configuration is in collision!');
            end
            if obj.checkCollisionDebug(obj.Q_Goal, 'Goal')
                error('FATAL: Goal configuration is in collision!');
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
            % 3D 绘图初始化
            figure(1); clf; hold on; grid on; axis equal; view(3);
            xlim(obj.Params.map_limits(1,:)); 
            ylim(obj.Params.map_limits(2,:));
            zlim(obj.Params.map_limits(3,:));
            
            obj.drawObstacle();
            obj.plotRobot(obj.Q_Start, 'g', 0.1);
            obj.plotRobot(obj.Q_Goal, 'r', 0.1);
            title('3D Bi-directional RRT (Running...)');
            xlabel('X'); ylabel('Y'); zlabel('Z');
            
            tree_flag = 0; 
            tic;
            
            for i = 1:obj.Params.max_iter
                % 1. 采样 (9维)
                if rand < 0.1
                    if tree_flag == 0, q_rand = obj.Q_Goal; else, q_rand = obj.Q_Start; end
                else
                    q_rand = zeros(1, 9);
                    % XYZ
                    for k=1:3
                        q_rand(k) = obj.Params.map_limits(k,1) + range(obj.Params.map_limits(k,:)) * rand;
                    end
                    % Angles (Roll/Pitch/Yaw + Joints) -> Random -pi to pi
                    q_rand(4:9) = (rand(1,6) * 2 * pi) - pi;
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
            obj.drawObstacle();
            title('3D Trajectory Animation');
            
            path = obj.FinalPath;
            
            % 绘制末端轨迹
            ee_traj = zeros(size(path,1), 3);
            for k = 1:size(path,1)
                [~, joints] = obj.getKinematics(path(k,:));
                ee_traj(k,:) = joints(end,:); 
            end
            plot3(path(:,1), path(:,2), path(:,3), 'b--', 'LineWidth', 1); % 基座
            plot3(ee_traj(:,1), ee_traj(:,2), ee_traj(:,3), 'm-', 'LineWidth', 1.5); % 末端
            
            % 动画对象初始化
            % 基座 (Patch)
            h_base = patch('Vertices', [], 'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8], ...
                           'FaceColor', [0.6 0.6 1], 'FaceAlpha', 0.8);
            % 机械臂 (Line)
            h_arm = plot3([],[],[], 'k-o', 'LineWidth', 3, 'MarkerFaceColor','k', 'MarkerSize', 4);
            
            len = size(path,1);
            step = max(1, floor(len/100));
            
            for i = 1:step:len
                q = path(i,:);
                [T_base, joints] = obj.getKinematics(q);
                
                % 更新基座
                base_verts = obj.getBoxVertices(q(1:3), T_base(1:3,1:3), obj.Sys.dim_base);
                set(h_base, 'Vertices', base_verts);
                
                % 更新手臂 [BaseCenter -> J1 -> J2 -> J3 -> EE]
                arm_points = [q(1:3); joints];
                set(h_arm, 'XData', arm_points(:,1), 'YData', arm_points(:,2), 'ZData', arm_points(:,3));
                
                drawnow;
                % pause(0.01);
            end
            obj.plotRobot(path(end,:), 'g', 0.5);
        end
        % ... (在 animate 函数之后添加) ...

        function exportData(obj, filename)
            if ~obj.IsPathFound
                warning('Cannot export: No path found!');
                return;
            end
            
            fprintf('Exporting path data to %s ...\n', filename);
            
            % 1. 获取路径数据 [N x 9]
            % Col: [x, y, z, roll, pitch, yaw, q1, q2, q3]
            rrt_path = obj.FinalPath;
            
            % 2. 获取障碍物信息 (转换成 Julia 方便读取的结构)
            % MATLAB是Box: [x, y, z, w, d, h]
            % 我们将其导出，Julia 端可以用包围球近似，或者直接依赖 RRT 的路径引导
            obs_info = obj.Obstacle; 
            
            % 3. 系统参数
            sys_dim = obj.Sys.dim_base;
            link_len = obj.Sys.link_lengths;
            
            % 4. 保存为 .mat 文件 (v7 格式以确保 Julia 兼容性)
            save(filename, 'rrt_path', 'obs_info', 'sys_dim', 'link_len', '-v7');
            
            fprintf('Done. You can now load this in Julia.\n');
        end
    end
    
    % =====================================================================
    % RRT Logic (Protected)
    % =====================================================================
    methods (Access = protected)
        
        function [tree, q_new, status] = extend(obj, tree, q_tgt)
            status = 0; 
            [idx, q_near] = obj.nearestNeighbor(tree, q_tgt);
            [q_new, valid] = obj.steer(q_near, q_tgt);
            
            if valid
                tree.q = [tree.q; q_new];
                tree.parent = [tree.parent; idx];
                
                % 画3D树枝 (淡灰色)
                plot3([q_near(1), q_new(1)], [q_near(2), q_new(2)], [q_near(3), q_new(3)], ...
                      'Color', [0.8 0.8 0.8 0.3]);
                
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
            % 角度差处理 (4:9 都是角度)
            vec(4:9) = SpaceRobotPlanner3D.angDiffVecBatch(vec(4:9)); 
            
            dst = norm(vec .* obj.Params.weights); % 加权距离归一化
            
            % 简单的线性插值
            if dst > step
                 % 重新归一化以便按物理步长走
                 % 这里为了简化，直接按比例缩小向量
                 scale = step / dst;
                 q_new = q_from + vec * scale;
            else
                q_new = q_to;
            end
            
            % 碰撞检测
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
            % 角度处理
            diff(:, 4:9) = SpaceRobotPlanner3D.angDiffVecBatch(diff(:, 4:9));
            
            w = obj.Params.weights;
            % 加权欧氏距离
            dists = sum((diff .* repmat(w, n, 1)).^2, 2);
            [~, idx] = min(dists);
            q_near = tree.q(idx, :);
        end
        
        function d = distWeighted(obj, q1, q2)
            diff = q1 - q2;
            diff(4:9) = SpaceRobotPlanner3D.angDiffVecBatch(diff(4:9));
            d = norm(diff .* obj.Params.weights);
        end
        
        function constructPath(obj, start_to_goal)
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
    end
    
    % =====================================================================
    % Geometry & Collision (3D)
    % =====================================================================
    methods (Access = protected)
        
    function hit = checkCollision(obj, q)
                hit = false;
                obs_center = obj.Obstacle(1:3);
                obs_radius = obj.Obstacle(4);

                % 为了安全，给 RRT 加一点点膨胀半径 (比如 0.05m)
                % 这样 RRT 生成的路径离球体表面至少有 5cm 距离，给 SOS 留出优化空间
                check_radius = obs_radius + 0.05; 

                [T_base, joints] = obj.getKinematics(q);
                base_pos = q(1:3);

                % 1. 基座碰撞 (采样点检测)
                % 我们检测基座的中心 + 8个顶点
                base_verts = obj.getBoxVertices(base_pos, T_base(1:3,1:3), obj.Sys.dim_base);

                % 检查基座中心
                if norm(base_pos - obs_center) <= check_radius
                     hit = true; return;
                end

                % 检查基座8个顶点
                for k=1:8
                    if norm(base_verts(k,:) - obs_center) <= check_radius
                        hit = true; return;
                    end
                end

                % 2. 机械臂连杆碰撞 (采样检测)
                points = [base_pos; joints]; 
                for i = 1:size(points,1)-1
                    p1 = points(i,:);
                    p2 = points(i+1,:);

                    % 线段采样
                    vec = p2 - p1;
                    len = norm(vec);
                    if len < 1e-3, continue; end

                    samples = ceil(len / 0.1); 
                    for j = 0:samples
                        pt = p1 + vec * (j/samples);
                        % 核心修改：检查点到球心的距离
                        if norm(pt - obs_center) <= check_radius
                            hit = true; return;
                        end
                    end
                end
    end

        function hit = checkCollisionDebug(obj, q, name)
            hit = obj.checkCollision(q);
            if hit
                fprintf('Debug: %s is colliding.\n', name);
            end
        end
        
        function [T_base, joints] = getKinematics(obj, q)
            % q: [x, y, z, r, p, y, q1, q2, q3]
            pos = q(1:3);
            rot = q(4:6);
            angles = q(7:9);
            lens = obj.Sys.link_lengths;
            
            % 基座变换矩阵
            R_base = SpaceRobotPlanner3D.eul2rotm(rot);
            T_base = eye(4);
            T_base(1:3,1:3) = R_base;
            T_base(1:3,4) = pos';
            
            % 计算关节位置 (简化运动学：所有关节都在一条链上，且轴向简单变化)
            % J1: 假设安装在基座前方中心
            % J1 在基座坐标系下的位置
            p_j1_local = [obj.Sys.dim_base(1)/2; 0; 0]; 
            p_j1 = (T_base * [p_j1_local; 1])';
            p_j1 = p_j1(1:3);
            
            % 简单的3D机械臂连杆计算 (使用轴角旋转)
            % Link 1: 绕 Z 轴转 (Yaw like)
            vec1 = (R_base * SpaceRobotPlanner3D.eul2rotm([0,0,angles(1)]) * [lens(1);0;0])';
            p_j2 = p_j1 + vec1;
            
            % Link 2: 绕 Y 轴转 (Pitch like)
            % 注意：旋转是累积的
            R_2 = R_base * SpaceRobotPlanner3D.eul2rotm([0,0,angles(1)]) * SpaceRobotPlanner3D.eul2rotm([0,angles(2),0]);
            vec2 = (R_2 * [lens(2);0;0])';
            p_j3 = p_j2 + vec2;
            
            % Link 3: 绕 Y 轴转 (Pitch like)
            R_3 = R_2 * SpaceRobotPlanner3D.eul2rotm([0,angles(3),0]);
            vec3 = (R_3 * [lens(3);0;0])';
            p_ee = p_j3 + vec3;
            
            joints = [p_j1; p_j2; p_j3; p_ee];
        end
        
        function verts = getBoxVertices(~, center, R, dims)
            % 计算旋转后的立方体8个顶点
            dx = dims(1)/2; dy = dims(2)/2; dz = dims(3)/2;
            % 局部坐标下的8个顶点
            local_verts = [
                -dx, -dy, -dz;
                 dx, -dy, -dz;
                 dx,  dy, -dz;
                -dx,  dy, -dz;
                -dx, -dy,  dz;
                 dx, -dy,  dz;
                 dx,  dy,  dz;
                -dx,  dy,  dz;
            ]'; 
            % 旋转并平移
            verts = (center' + R * local_verts)';
        end

        function plotRobot(obj, q, color, alpha)
            [T_base, joints] = obj.getKinematics(q);
            
            % 1. 画基座
            verts = obj.getBoxVertices(q(1:3), T_base(1:3,1:3), obj.Sys.dim_base);
            faces = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
            patch('Vertices', verts, 'Faces', faces, ...
                  'FaceColor', color, 'FaceAlpha', alpha, 'EdgeColor', 'k');
              
            % 2. 画手臂
            pts = [q(1:3); joints];
            plot3(pts(:,1), pts(:,2), pts(:,3), 'k-o', 'LineWidth', 2, 'MarkerFaceColor', color);
        end
        
        function drawObstacle(obj)
                    % obs: [cx, cy, cz, r]
                    c = obj.Obstacle(1:3);
                    r = obj.Obstacle(4);

                    [x, y, z] = sphere(20);

                    % 绘图：半透明红色球体
                    surf(x*r + c(1), y*r + c(2), z*r + c(3), ...
                         'FaceColor', [0.8 0.2 0.2], ...
                         'FaceAlpha', 0.5, ...
                         'EdgeColor', 'none', ...
                         'FaceLighting', 'gouraud');
                    light('Position', [1 1 1]); % 加个光照让球体更有立体感
                end
    end
    
    % =====================================================================
    % Static Math Helpers
    % =====================================================================
    
    
    
    methods (Static)
        function out = angDiffVecBatch(v)
            % 将角度差限制在 -pi 到 pi
            out = mod(v + pi, 2*pi) - pi;
        end
        
        function R = eul2rotm(rpy)
            % 简单的欧拉角转旋转矩阵 (XYZ顺序)
            % r: roll (x), p: pitch (y), y: yaw (z)
            cx = cos(rpy(1)); sx = sin(rpy(1));
            cy = cos(rpy(2)); sy = sin(rpy(2));
            cz = cos(rpy(3)); sz = sin(rpy(3));
            
            Rx = [1 0 0; 0 cx -sx; 0 sx cx];
            Ry = [cy 0 sy; 0 1 0; -sy 0 cy];
            Rz = [cz -sz 0; sz cz 0; 0 0 1];
            
            R = Rz * Ry * Rx;
        end
        
        function hit = pointInBox(pt, box)
            % box: [x, y, z, w, d, h]
            hit = pt(1) >= box(1) && pt(1) <= box(1)+box(4) && ...
                  pt(2) >= box(2) && pt(2) <= box(2)+box(5) && ...
                  pt(3) >= box(3) && pt(3) <= box(3)+box(6);
        end
        
        function hit = segmentBoxCollision(p1, p2, box)
            % 3D 线段 vs AABB 采样检测法
            hit = false;
            vec = p2 - p1;
            len = norm(vec);
            if len < 1e-3, return; end
            
            % 每 0.1m 采样一个点
            samples = ceil(len / 0.1); 
            for i = 0:samples
                pt = p1 + vec * (i/samples);
                if SpaceRobotPlanner3D.pointInBox(pt, box)
                    hit = true; return;
                end
            end
        end
    end
    
    
    
end