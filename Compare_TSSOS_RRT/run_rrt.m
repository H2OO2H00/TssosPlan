function run_rrt()
%RUN_RRT 运行对齐版双向 RRT，结果保存到 results/rrt_result.mat

    this_dir = fileparts(mfilename('fullpath'));
    addpath(this_dir);
    addpath(fullfile(this_dir, '..', 'RRT_TSSOS'));

    cfg = config_shared();
    if ~exist(cfg.result_dir, 'dir')
        mkdir(cfg.result_dir);
    end

    planner = SpaceRobotPlanner3D_aligned();

    fprintf('\n>>> Running Bi-RRT (aligned scene)...\n');
    t0 = tic;
    success = planner.plan();
    elapsed = toc(t0);

    out_file = fullfile(cfg.result_dir, 'rrt_result.mat');

    meta = struct();
    meta.success   = success;
    meta.elapsed   = elapsed;
    meta.q_start   = planner.Q_Start;
    meta.q_goal    = planner.Q_Goal;
    meta.obstacles = planner.Obstacle;
    meta.sys       = planner.Sys;
    meta.max_iter  = planner.Params.max_iter;
    meta.config    = cfg;

    if success
        meta.num_waypoints = size(planner.FinalPath, 1);
        meta.num_nodes_start = size(planner.TreeStart.q, 1);
        meta.num_nodes_goal  = size(planner.TreeGoal.q, 1);
        rrt_path = planner.FinalPath;
        save(out_file, 'rrt_path', 'meta', '-v7');
        fprintf('RRT SUCCESS in %.2f s, %d waypoints -> %s\n', ...
            elapsed, meta.num_waypoints, out_file);
    else
        rrt_path = [];
        save(out_file, 'rrt_path', 'meta', '-v7');
        fprintf('RRT FAILED after %.2f s (max_iter=%d). Saved to %s\n', ...
            elapsed, planner.Params.max_iter, out_file);
    end
end
