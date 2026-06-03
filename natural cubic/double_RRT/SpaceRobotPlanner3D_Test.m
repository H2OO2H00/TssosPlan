classdef SpaceRobotPlanner3D_Test < handle
    % SpaceRobotPlanner3D_Test
    % 修复了 getKinematics 中的向量维度不一致问题
    
    properties
        % --- 1. 系统参数 ---
        Sys = struct('dim_base', [0.5, 0.4, 0.3], ... 
                     'link_lengths', [0.6, 0.6, 0.5]); 
                 
        % --- 2. 障碍物 ---
        Obstacle = [0.8, -0.6, -0.6,  0.5, 1.2, 1.2];
        
        % --- 3. 状态定义 ---
        Q_Start
        Q_Goal
        
        % --- 4. 算法参数 ---
        Params = struct('step_size', 0.2, ... 
                        'max_iter', 10000, ...
                        'map_limits', [-1.0, 3.0; -1.5, 1.5; -1.5, 1.5], ... 
                        'weights', [1, 1, 1, 0.5, 0.5, 0.5, 0.3, 0.3, 0.3]); 
        
        TreeStart
        TreeGoal
        FinalPath = [];
        IsPathFound = false;
    end
    
    methods
        function obj = SpaceRobotPlanner3D_Test()
            % Start: Base[0,0,0], Joints[0.5, -2.0, 0.5]
            % Goal: Base[2.0,0,0], BaseRot[0, 30, 45]deg, Joints[0, -0.5, 0]
            obj.Q_Start = [0, 0, 0,  0,0,0,  0.5, -2.0, 0.5]; 
            obj.Q_Goal  = [2.0, 0.0, 0.0,  0, deg2rad(30), deg2rad(45),  0.0, -0.5, 0.0];
            
            obj.initTrees();
            if obj.checkCollisionDebug(obj.Q_Start, 'Start') || obj.checkCollisionDebug(obj.Q_Goal, 'Goal')
                error('Start or Goal collision!');
            end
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
            
            obj.drawObstacle();
            obj.plotRobot(obj.Q_Start, 'g', 0.1);
            obj.plotRobot(obj.Q_Goal, 'r', 0.1);
            title('Comparing: Bi-RRT vs TSSOS');
            
            tree_flag = 0; 
            tic;
            
            for i = 1:obj.Params.max_iter
                if rand < 0.1
                    if tree_flag == 0, q_tgt = obj.Q_Goal; else, q_tgt = obj.Q_Start; end
                else
                    q_tgt = zeros(1, 9);
                    for k=1:3, q_tgt(k) = obj.Params.map_limits(k,1) + range(obj.Params.map_limits(k,:)) * rand; end
                    q_tgt(4:9) = (rand(1,6) * 2 * pi) - pi;
                end
                
                if tree_flag == 0
                    [obj.TreeStart, q_new, s1] = obj.extend(obj.TreeStart, q_tgt);
                    if s1 ~= 0
                        [obj.TreeGoal, ~, s2] = obj.connect(obj.TreeGoal, q_new);
                        if s2 == 1, obj.constructPath(true); break; end
                    end
                else
                    [obj.TreeGoal, q_new, s1] = obj.extend(obj.TreeGoal, q_tgt);
                    if s1 ~= 0
                        [obj.TreeStart, ~, s2] = obj.connect(obj.TreeStart, q_new);
                        if s2 == 1, obj.constructPath(false); break; end
                    end
                end
                tree_flag = ~tree_flag;
                
                if mod(i, 500) == 0, drawnow limitrate; end
            end
            
            time_spent = toc;
            success = obj.IsPathFound;
            if success
                fprintf('RRT Success: Time %.2fs, Steps %d, Nodes %d\n', ...
                    time_spent, size(obj.FinalPath,1), size(obj.TreeStart.q,1)+size(obj.TreeGoal.q,1));
            else
                fprintf('RRT Failed.\n');
            end
        end
        
        function animate(obj)
            if ~obj.IsPathFound, return; end
            figure(2); clf; hold on; grid on; axis equal; view(3);
            xlim(obj.Params.map_limits(1,:)); ylim(obj.Params.map_limits(2,:)); zlim(obj.Params.map_limits(3,:));
            obj.drawObstacle();
            h_base = patch('Vertices', [], 'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8], 'FaceColor', 'b', 'FaceAlpha', 0.3);
            h_arm = plot3([],[],[], 'k-o', 'LineWidth', 2);
            
            path = obj.FinalPath;
            for i = 1:size(path,1)
                q = path(i,:);
                [T_base, joints] = obj.getKinematics(q);
                base_verts = obj.getBoxVertices(q(1:3), T_base(1:3,1:3), obj.Sys.dim_base);
                set(h_base, 'Vertices', base_verts);
                pts = [q(1:3); joints];
                set(h_arm, 'XData', pts(:,1), 'YData', pts(:,2), 'ZData', pts(:,3));
                drawnow; pause(0.05);
            end
        end
    end
    
    methods (Access = protected)
        function [tree, q_new, status] = extend(obj, tree, q_tgt)
            status = 0; 
            [idx, q_near] = obj.nearestNeighbor(tree, q_tgt);
            [q_new, valid] = obj.steer(q_near, q_tgt);
            if valid
                tree.q = [tree.q; q_new];
                tree.parent = [tree.parent; idx];
                if obj.distWeighted(q_new, q_tgt) < 1e-2, status = 2; else, status = 1; end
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
            vec = q_to - q_from;
            vec(4:9) = SpaceRobotPlanner3D_Test.angDiffVecBatch(vec(4:9)); 
            dst = norm(vec .* obj.Params.weights);
            scale = min(1.0, obj.Params.step_size / dst);
            q_new = q_from + vec * scale;
            
            valid = true;
            for k=1:5
                if obj.checkCollision(q_from + (q_new-q_from)*(k/5)), valid = false; break; end
            end
        end
        
        function [idx, q_near] = nearestNeighbor(obj, tree, q_samp)
            diff = tree.q - repmat(q_samp, size(tree.q,1), 1);
            diff(:, 4:9) = SpaceRobotPlanner3D_Test.angDiffVecBatch(diff(:, 4:9));
            [~, idx] = min(sum((diff .* obj.Params.weights).^2, 2));
            q_near = tree.q(idx, :);
        end
        
        function d = distWeighted(obj, q1, q2)
            d = q1-q2; d(4:9) = SpaceRobotPlanner3D_Test.angDiffVecBatch(d(4:9));
            d = norm(d .* obj.Params.weights);
        end
        
        function constructPath(obj, start_to_goal)
            p1 = []; c = size(obj.TreeStart.q,1);
            while c~=0, p1=[obj.TreeStart.q(c,:); p1]; c=obj.TreeStart.parent(c); end
            p2 = []; c = size(obj.TreeGoal.q,1);
            while c~=0, p2=[p2; obj.TreeGoal.q(c,:)]; c=obj.TreeGoal.parent(c); end
            obj.FinalPath = [p1; p2]; obj.IsPathFound = true;
        end
        
        function hit = checkCollision(obj, q)
            hit = false;
            [T_base, joints] = obj.getKinematics(q);
            pts = [q(1:3); joints];
            for i=1:size(pts,1)-1
                if SpaceRobotPlanner3D_Test.segmentBoxCollision(pts(i,:), pts(i+1,:), obj.Obstacle), hit=true; return; end
            end
            bv = obj.getBoxVertices(q(1:3), T_base(1:3,1:3), obj.Sys.dim_base);
            for k=1:8, 
                if SpaceRobotPlanner3D_Test.pointInBox(bv(k,:), obj.Obstacle), hit=true; return; end; 
            end
        end
        
        function hit = checkCollisionDebug(obj, q, name)
            hit = obj.checkCollision(q);
            if hit, fprintf('Debug: %s colliding.\n', name); end
        end
        
        function [T_base, joints] = getKinematics(obj, q)
            R_base = SpaceRobotPlanner3D_Test.eul2rotm(q(4:6));
            T_base = eye(4); T_base(1:3,1:3)=R_base; T_base(1:3,4)=q(1:3)';
            
            l = obj.Sys.link_lengths; a = q(7:9);
            
            % [修复点] 去掉了 p0 的转置符号，保持为 1x3 行向量
            p0 = q(1:3); 
            
            % Link 1 (Rot Z)
            v1 = (R_base * SpaceRobotPlanner3D_Test.eul2rotm([0,0,a(1)]) * [l(1);0;0])';
            p1 = p0 + v1;
            
            % Link 2 (Rot Y relative)
            R2 = R_base * SpaceRobotPlanner3D_Test.eul2rotm([0,0,a(1)]) * SpaceRobotPlanner3D_Test.eul2rotm([0,a(2),0]);
            v2 = (R2 * [l(2);0;0])';
            p2 = p1 + v2;
            
            % Link 3 (Rot Y relative)
            R3 = R2 * SpaceRobotPlanner3D_Test.eul2rotm([0,a(3),0]);
            v3 = (R3 * [l(3);0;0])';
            p3 = p2 + v3;
            
            joints = [p0; p1; p2; p3]; 
        end
        
        function verts = getBoxVertices(~, c, R, d)
            v = [-d(1) -d(2) -d(3); d(1) -d(2) -d(3); d(1) d(2) -d(3); -d(1) d(2) -d(3);
                 -d(1) -d(2) d(3); d(1) -d(2) d(3); d(1) d(2) d(3); -d(1) d(2) d(3)]' ./ 2;
            verts = (c' + R * v)';
        end
        
        function drawObstacle(obj)
             o = obj.Obstacle;
             x=[0 1 1 0 0 1 1 0]*o(4)+o(1); y=[0 0 1 1 0 0 1 1]*o(5)+o(2); z=[0 0 0 0 1 1 1 1]*o(6)+o(3);
             patch('Vertices', [x' y' z'], 'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8], 'FaceColor', 'r', 'FaceAlpha', 0.5);
        end
        
        function plotRobot(obj, q, c, a)
            [T, J] = obj.getKinematics(q);
            bv = obj.getBoxVertices(q(1:3), T(1:3,1:3), obj.Sys.dim_base);
            patch('Vertices', bv, 'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8], 'FaceColor', c, 'FaceAlpha', a);
            plot3([q(1);J(:,1)], [q(2);J(:,2)], [q(3);J(:,3)], 'Color', c, 'LineWidth', 2, 'Marker', 'o');
        end
    end
    
    methods (Static)
        function out = angDiffVecBatch(v), out = mod(v + pi, 2*pi) - pi; end
        function R = eul2rotm(rpy)
            cx=cos(rpy(1)); sx=sin(rpy(1)); cy=cos(rpy(2)); sy=sin(rpy(2)); cz=cos(rpy(3)); sz=sin(rpy(3));
            R = [cz -sz 0; sz cz 0; 0 0 1] * [cy 0 sy; 0 1 0; -sy 0 cy] * [1 0 0; 0 cx -sx; 0 sx cx];
        end
        function h = pointInBox(p, b), h=p(1)>=b(1)&&p(1)<=b(1)+b(4)&&p(2)>=b(2)&&p(2)<=b(2)+b(5)&&p(3)>=b(3)&&p(3)<=b(3)+b(6); end
        function h = segmentBoxCollision(p1, p2, b)
            v=p2-p1; l=norm(v); h=false; if l<1e-3,return;end; s=ceil(l/0.1);
            for i=0:s, if SpaceRobotPlanner3D_Test.pointInBox(p1+v*(i/s), b), h=true; return; end; end
        end
    end
end