function run_trajopt_rrt()
%RUN_TRAJOPT_RRT  使用RRT初始轨迹运行TrajOpt（推荐）

    this_dir = fileparts(mfilename('fullpath'));
    addpath(this_dir);
    addpath(fullfile(this_dir, 'trajopt'));

    cfg = config_shared();

    fprintf('\n>>> Running TrajOpt SCP (init=rrt - collision-free)...\n');
    t0 = tic;
    [traj_path, info] = trajopt_scp(cfg, 'rrt');
    elapsed = toc(t0);

    meta = struct();
    meta.success = info.success;
    meta.converged = info.converged;
    meta.elapsed = elapsed;
    meta.scp_iters = info.scp_iters;
    meta.init_mode = info.init_mode;
    meta.final_cost = info.final_cost;
    meta.collision_free = info.collision_free;
    meta.min_margin = info.min_margin;
    meta.history = info.history;
    meta.config = cfg;

    out_file = fullfile(cfg.result_dir, 'trajopt_result_rrt.mat');
    save(out_file, 'traj_path', 'meta', '-v7');

    fprintf('TrajOpt done: success=%d, converged=%d, collision_free=%d, time=%.2fs\n', ...
        meta.success, meta.converged, meta.collision_free, elapsed);
    fprintf('Saved -> %s\n', out_file);
end
