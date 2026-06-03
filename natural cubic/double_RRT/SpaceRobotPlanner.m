classdef SpaceRobotPlanner < handle
    % SpaceRobotPlanner 
    % 实现基于 Bi-RRT 的空间机器人（漂浮基座 + 2机械臂）路径规划
    
    properties
        % --- 1. 系统参数 ---
        Sys = struct('dim_base', 0.4, ...
                     'base_h_dist', 0.4, ...
                     'l1', 0.6, ...
                     'l2', 0.6);
                 
        % --- 2. 障碍物 [x, y, w, h] ---
        Obstacle = [0.8, -0.2, 0.3, 0.3];
        
        % --- 3. 起点与终点 ---
        Q_Start = [0, 0, 0, 0.982, -2.608];
        Q_Goal  = [1.5, 0.8, deg2rad(20), 0.1, -1.5];
        
        % --- 4. 算法参数 ---
        Params = struct('step_size', 0.2, ...
                        'max_iter', 10000, ...
                        'map_limits', [-0.8, 2.5; -1.0, 1.5], ...
                        'weights', [1, 1, 0.5, 0.5, 0.5]); % 距离权重
        
        % --- 5. 内部状态 (树与路径) ---
        TreeStart
        TreeGoal
        FinalPath = [];
        IsPathFound = false;
    end
    
    methods
        function obj = SpaceRobotPlanner()
            % 构造函数：初始化并执行安全检查
            obj.initTrees();
            
            disp('Checking Start/Goal validity...');
            if obj.checkCollisionDebug(obj.Q_Start, 'Start')
                error('FATAL: Start configuration is in collision!');
            end
            if obj.checkCollisionDebug(obj.Q_Goal, 'Goal')
                error('FATAL: Goal configuration is in collision!');
            end
            disp('Configuration valid. Planner ready.');
        end
        
        function initTrees(obj)
            % 初始化树结构
            obj.TreeStart = struct('q', obj.Q_Start, 'parent', 0);
            obj.TreeGoal  = struct('q', obj.Q_Goal, 'parent', 0);
            obj.FinalPath = [];
            obj.IsPathFound = false;
        end
        
        function success = plan(obj)
            % 主规划循环 (Bi-RRT Logic)
            figure(1); clf; hold on; axis equal; grid on;
            xlim(obj.Params.map_limits(1,:)); ylim(obj.Params.map_limits(2,:));
            obj.drawObstacle();
            obj.plotRobot(obj.Q_Start, 'g', 0.2);
            obj.plotRobot(obj.Q_Goal, 'r', 0.2);
            title('Bi-directional RRT (Running...)');
            xlabel('X [m]'); ylabel('Y [m]');
            
            tree_flag = 0; % 0:Extend Start, 1:Extend Goal
            tic;
            
            for i = 1:obj.Params.max_iter
                % 1. 采样
                if rand < 0.1
                    if tree_flag == 0, q_rand = obj.Q_Goal; else, q_rand = obj.Q_Start; end
                else
                    rand_x = obj.Params.map_limits(1,1) + range(obj.Params.map_limits(1,:)) * rand;
                    rand_y = obj.Params.map_limits(2,1) + range(obj.Params.map_limits(2,:)) * rand;
                    rand_ang = (rand(1,3) * 2 * pi) - pi;
                    q_rand = [rand_x, rand_y, rand_ang];
                end
                
                % 2. 双向扩展
                if tree_flag == 0
                    % Start -> Goal
                    [obj.TreeStart, q_new, s1] = obj.extend(obj.TreeStart, q_rand);
                    if s1 ~= 0
                        [obj.TreeGoal, ~, s2] = obj.connect(obj.TreeGoal, q_new);
                        if s2 == 1, obj.constructPath(true); break; end
                    end
                else
                    % Goal -> Start
                    [obj.TreeGoal, q_new, s1] = obj.extend(obj.TreeGoal, q_rand);
                    if s1 ~= 0
                        [obj.TreeStart, ~, s2] = obj.connect(obj.TreeStart, q_new);
                        if s2 == 1, obj.constructPath(false); break; end
                    end
                end
                
                tree_flag = ~tree_flag;
                
                % 动态绘图更新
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
            % 轨迹可视化
            if ~obj.IsPathFound
                warning('No path found to animate.');
                return;
            end
            
            figure(2); clf; hold on; axis equal; grid on;
            xlim(obj.Params.map_limits(1,:)); ylim(obj.Params.map_limits(2,:));
            obj.drawObstacle();
            title('Final Trajectory Animation');
            
            path = obj.FinalPath;
            
            % 1. 绘制基座轨迹
            plot(path(:,1), path(:,2), 'b--', 'LineWidth', 1, 'DisplayName', 'Base Trajectory');
            
            % 2. 计算并绘制末端执行器轨迹
            ee_traj = zeros(size(path,1), 2);
            for k = 1:size(path,1)
                nodes = obj.getKinematics(path(k,:));
                ee_traj(k,:) = nodes(:,4)';
            end
            plot(ee_traj(:,1), ee_traj(:,2), 'm-', 'LineWidth', 1.5, 'DisplayName', 'EE Trajectory');
            legend show;
            
            % 3. 动画播放
            h_base = patch('XData',[],'YData',[],'FaceColor',[0.6 0.6 1],'FaceAlpha',0.9);
            h_arm = plot([],[], 'k-o', 'LineWidth', 2, 'MarkerFaceColor','k');
            h_link0 = plot([],[], 'Color', [0.5 0.5 0.5], 'LineWidth', 3);
            
            len = size(path,1);
            step = max(1, floor(len/100));
            
            for i = 1:step:len
                nodes = obj.getKinematics(path(i,:));
                corners = obj.getCorners(nodes(:,1), path(i,3), obj.Sys.dim_base, obj.Sys.dim_base);
                
                set(h_base, 'XData', corners(1,:), 'YData', corners(2,:));
                set(h_link0, 'XData', [nodes(1,1) nodes(1,2)], 'YData', [nodes(2,1) nodes(2,2)]);
                set(h_arm, 'XData', nodes(1,2:4), 'YData', nodes(2,2:4));
                drawnow;
                pause(0.02);
            end
            obj.plotRobot(path(end,:), 'g', 0.5);
        end
    end
    
    % =====================================================================
    % Core RRT Logic (Protected)
    % =====================================================================
    methods (Access = protected)
        
        function [tree, q_new, status] = extend(obj, tree, q_tgt)
            % 扩展树：0:Fail, 1:Advanced, 2:Reached
            status = 0;
            [idx, q_near] = obj.nearestNeighbor(tree, q_tgt);
            
            [q_new, valid] = obj.steer(q_near, q_tgt);
            
            if valid
                tree.q = [tree.q; q_new];
                tree.parent = [tree.parent; idx];
                
                % 画树枝
                plot([q_near(1), q_new(1)], [q_near(2), q_new(2)], 'Color', [0.8 0.8 0.8 0.5]);
                
                if obj.distWeighted(q_new, q_tgt) < 1e-3
                    status = 2;
                else
                    status = 1;
                end
            end
        end
        
        function [tree, q_final, status] = connect(obj, tree, q_tgt)
            % 贪心连接
            q_final = [];
            status = 0;
            while true
                [tree, q_new, s] = obj.extend(tree, q_tgt);
                if s == 0, return; end
                if s == 2
                    q_final = q_new;
                    status = 1;
                    return;
                end
            end
        end
        
        function [q_new, valid] = steer(obj, q_from, q_to)
            step = obj.Params.step_size;
            vec = q_to - q_from;
            vec(3:5) = SpaceRobotPlanner.angDiffVec(q_from(3:5), q_to(3:5));
            
            dst = norm(vec);
            if dst > step
                q_new = q_from + (vec / dst) * step;
            else
                q_new = q_to;
            end
            
            % 连续碰撞检测
            valid = true;
            check_steps = 5;
            for k = 1:check_steps
                q_check = q_from + (q_new - q_from) * (k/check_steps);
                if obj.checkCollision(q_check)
                    valid = false; return;
                end
                % 关节限位
                if abs(q_check(4)) > 3.0 || abs(q_check(5)) > 3.0
                    valid = false; return;
                end
            end
        end
        
        function constructPath(obj, start_connected_to_goal)
            % 回溯路径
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
        
        function [idx, q_near] = nearestNeighbor(obj, tree, q_samp)
            n = size(tree.q, 1);
            diff = tree.q - repmat(q_samp, n, 1);
            diff(:, 3:5) = SpaceRobotPlanner.angDiffVecBatch(diff(:, 3:5));
            w = obj.Params.weights;
            dists = sum((diff .* repmat(w, n, 1)).^2, 2);
            [~, idx] = min(dists);
            q_near = tree.q(idx, :);
        end
        
        function d = distWeighted(obj, q1, q2)
            diff = q1 - q2;
            diff(3:5) = SpaceRobotPlanner.angDiffVec(q1(3:5), q2(3:5));
            d = norm(diff .* obj.Params.weights);
        end
    end
    
    % =====================================================================
    % Geometry & Collision (Protected)
    % =====================================================================
    methods (Access = protected)
        
        function collision = checkCollision(obj, q)
            collision = false;
            obs = obj.Obstacle;
            nodes = obj.getKinematics(q);
            
            % Base
            base_corners = obj.getCorners(nodes(:,1), q(3), obj.Sys.dim_base, obj.Sys.dim_base);
            if SpaceRobotPlanner.rectCollision(base_corners, obs), collision = true; return; end
            
            % Links
            if SpaceRobotPlanner.segmentBoxCollision(nodes(:,2), nodes(:,3), obs), collision = true; return; end
            if SpaceRobotPlanner.segmentBoxCollision(nodes(:,3), nodes(:,4), obs), collision = true; return; end
        end
        
        function hit = checkCollisionDebug(obj, q, name)
            hit = obj.checkCollision(q);
            if hit
                fprintf('Debug: %s configuration is hitting the obstacle.\n', name);
            end
        end
        
        function nodes = getKinematics(obj, q)
            pos = [q(1); q(2)];
            R = [cos(q(3)), -sin(q(3)); sin(q(3)), cos(q(3))];
            pj1 = pos + R * [obj.Sys.base_h_dist; 0];
            
            ang1 = q(3) + q(4);
            pj2 = pj1 + [obj.Sys.l1*cos(ang1); obj.Sys.l1*sin(ang1)];
            
            ang2 = ang1 + q(5);
            pee = pj2 + [obj.Sys.l2*cos(ang2); obj.Sys.l2*sin(ang2)];
            
            nodes = [pos, pj1, pj2, pee];
        end
        
        function plotRobot(obj, q, color, alpha)
            nodes = obj.getKinematics(q);
            corners = obj.getCorners(nodes(:,1), q(3), obj.Sys.dim_base, obj.Sys.dim_base);
            patch(corners(1,:), corners(2,:), color, 'FaceAlpha', alpha, 'EdgeColor', 'none');
            plot(nodes(1,2:4), nodes(2,2:4), [color '-o'], 'LineWidth', 2);
        end
        
        function drawObstacle(obj)
            rectangle('Position', obj.Obstacle, 'FaceColor', [0.8 0.2 0.2], 'EdgeColor', 'k');
        end
        
        function corners = getCorners(~, center, ang, w, h)
            R = [cos(ang), -sin(ang); sin(ang), cos(ang)];
            local = [-w/2, w/2, w/2, -w/2; -h/2, -h/2, h/2, h/2];
            corners = center + R * local;
        end
    end
    
    % =====================================================================
    % Static Math Helpers
    % =====================================================================
    methods (Static)
        function out = angDiffVec(a, b)
            out = mod(b - a + pi, 2*pi) - pi;
        end
        
        function out = angDiffVecBatch(delta)
            out = mod(delta + pi, 2*pi) - pi;
        end
        
        function hit = segmentBoxCollision(p1, p2, box)
            hit = false;
            vec = p2 - p1;
            samples = 10;
            for i=0:samples
                pt = p1 + vec * (i/samples);
                if pt(1)>=box(1) && pt(1)<=box(1)+box(3) && pt(2)>=box(2) && pt(2)<=box(2)+box(4)
                    hit = true; return;
                end
            end
        end
        
        function hit = rectCollision(corners, obs)
            hit = false;
            for k=1:4
                pt = corners(:,k);
                if pt(1)>=obs(1) && pt(1)<=obs(1)+obs(3) && pt(2)>=obs(2) && pt(2)<=obs(2)+obs(4)
                    hit = true; return;
                end
            end
        end
    end
end