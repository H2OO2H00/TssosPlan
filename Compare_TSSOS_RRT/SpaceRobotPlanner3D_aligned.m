classdef SpaceRobotPlanner3D_aligned < SpaceRobotPlanner3D_limit
    %SPACEROBOTPLANNER3D_ALIGNED 与 plan.jl 对齐初始条件/障碍物的 RRT 规划器
    %
    % 继承 RRT 算法逻辑，覆盖:
    %   - 场景参数 (config_shared)
    %   - 正运动学 (三关节均为 rotZ，与 plan.jl / visualize_plan.m 一致)

    methods
        function obj = SpaceRobotPlanner3D_aligned()
            cfg = config_shared();

            obj.Sys = struct('dim_base', cfg.sys.dim_base, ...
                             'link_lengths', cfg.sys.link_lengths);
            obj.Obstacle = cfg.obstacles;
            obj.JointLimits = cfg.joint_limits;
            obj.Q_Start = cfg.q_start;
            obj.Q_Goal  = cfg.q_goal;
            obj.Params  = cfg.rrt_params;

            obj.initTrees();

            disp('=== Aligned RRT (matched to plan.jl) ===');
            disp('Checking Start/Goal validity...');
            if obj.checkCollisionDebug(obj.Q_Start, 'Start')
                error('FATAL: Start configuration invalid!');
            end
            if obj.checkCollisionDebug(obj.Q_Goal, 'Goal')
                error('FATAL: Goal configuration invalid!');
            end
            disp('Configuration valid. Planner ready.');
        end
    end

    methods (Access = protected)
        function [T_base, joints] = getKinematics(obj, q)
            % 与 plan.jl / visualize_plan.m 一致: 基座 SE3 + 3×rotZ + 连杆沿 x
            cfg = config_shared();
            pos = q(1:3);
            R_base = SpaceRobotPlanner3D_limit.eul2rotm(q(4:6));
            angles = q(7:9);
            lens = cfg.sys.link_lengths;
            off = cfg.sys.j1_offset(:);

            T_base = eye(4);
            T_base(1:3, 1:3) = R_base;
            T_base(1:3, 4) = pos(:);

            T_j1 = T_base * [eye(3), off; 0 0 0 1];
            T_j2 = T_j1 * rotz_se3(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
            T_j3 = T_j2 * rotz_se3(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
            T_ee = T_j3 * rotz_se3(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];

            joints = [
                T_j1(1:3, 4)';
                T_j2(1:3, 4)';
                T_j3(1:3, 4)';
                T_ee(1:3, 4)';
            ];
        end
    end
end

function T = rotz_se3(th)
    c = cos(th); s = sin(th);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end
