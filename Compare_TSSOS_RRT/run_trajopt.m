function run_trajopt(init_mode)
%RUN_TRAJOPT  运行 TrajOpt SCP baseline
%   run_trajopt()              % 默认 linear 初始轨迹
%   run_trajopt('linear')      % 使用线性插值初始轨迹
%   run_trajopt('rrt')         % 使用 RRT 碰撞自由路径初始轨迹
%   run_trajopt('compare')     % 同时运行两种模式并对比

    this_dir = fileparts(mfilename('fullpath'));
    addpath(this_dir);
    addpath(fullfile(this_dir, 'trajopt'));

    cfg = config_shared();

    if nargin < 1 || isempty(init_mode)
        init_mode = cfg.trajopt_params.init_mode;
    end

    if strcmpi(init_mode, 'compare')
        fprintf('\n========================================\n');
        fprintf('  TrajOpt SCP 对比实验\n');
        fprintf('  对比 linear vs rrt 初始轨迹的影响\n');
        fprintf('========================================\n');
        
        fprintf('\n>>> [1/2] 运行 TrajOpt (init=linear)...\n');
        run_single_trajopt(cfg, 'linear', fullfile(cfg.result_dir, 'trajopt_result_linear.mat'));
        
        fprintf('\n>>> [2/2] 运行 TrajOpt (init=rrt)...\n');
        run_single_trajopt(cfg, 'rrt', fullfile(cfg.result_dir, 'trajopt_result_rrt.mat'));
        
        fprintf('\n========================================\n');
        fprintf('  对比实验完成！\n');
        fprintf('========================================\n');
        fprintf('结果文件:\n');
        fprintf('  - trajopt_result_linear.mat\n');
        fprintf('  - trajopt_result_rrt.mat\n');
        fprintf('\n使用 compare_vis 可视化对比结果\n');
        return;
    end

    if ~exist(cfg.result_dir, 'dir')
        mkdir(cfg.result_dir);
    end

    fprintf('\n>>> Running TrajOpt SCP (init=%s)...\n', init_mode);
    t0 = tic;
    [traj_path, info] = trajopt_scp(cfg, init_mode);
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

    suffix = '';
    if ~strcmpi(init_mode, 'linear')
        suffix = ['_' init_mode];
    end
    out_file = fullfile(cfg.result_dir, ['trajopt_result' suffix '.mat']);

    save(out_file, 'traj_path', 'meta', '-v7');

    fprintf('TrajOpt done: success=%d, converged=%d, collision_free=%d, time=%.2fs\n', ...
        meta.success, meta.converged, meta.collision_free, elapsed);
    fprintf('Saved -> %s\n', out_file);

    if ~meta.success
        fprintf('Note: TrajOpt 未完全成功 (局部方法可能陷入初值敏感区域)\n');
    end
end

function run_single_trajopt(cfg, init_mode, out_file)
    t0 = tic;
    [traj_path, info] = trajopt_scp(cfg, init_mode);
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

    save(out_file, 'traj_path', 'meta', '-v7');

    fprintf('  结果: success=%d, converged=%d, collision_free=%d, time=%.2fs\n', ...
        meta.success, meta.converged, meta.collision_free, elapsed);
    fprintf('  保存: %s\n', out_file);
end
