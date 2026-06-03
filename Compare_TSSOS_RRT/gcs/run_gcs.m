function [traj, info] = run_gcs()
%RUN_GCS  运行GCS轨迹规划 (使用MOSEK求解器)
%
%   使用真正的GCS (Graph of Convex Sets) 算法:
%   - 混合整数规划 (MIP) 建模
%   - MOSEK求解器求解
%   - 凸优化 + 二元变量选择

    this_dir = fileparts(mfilename('fullpath'));
    parent_dir = fileparts(this_dir);
    cd(parent_dir);

    addpath(parent_dir);
    addpath(this_dir);

    cfg = config_shared();

    if ~exist(cfg.result_dir, 'dir')
        mkdir(cfg.result_dir);
    end

    fprintf('\n========== GCS Planning (MOSEK) ==========\n');

    bounds = cfg.rrt_params.map_limits;

    start_pos = cfg.q_start(1:3);
    goal_pos = cfg.q_goal(1:3);

    fprintf('Step 1: 分解自由空间为凸集...\n');
    t0 = tic;

    params_iris = struct('max_regions', 15, 'min_volume', 0.8, 'max_iter', 50);
    regions = iris_decompose(cfg.obstacles, bounds, start_pos, goal_pos, params_iris);

    elapsed_iris = toc(t0);
    fprintf('  生成 %d 个凸集, 耗时 %.2f s\n', length(regions), elapsed_iris);

    fprintf('Step 2: GCS-MOSEK优化...\n');
    t0 = tic;

    params_gcs = struct();
    params_gcs.N_waypoints = 20;
    params_gcs.d_safe = cfg.trajopt_params.d_safe;
    params_gcs.obstacles = cfg.obstacles;
    params_gcs.time_limit = 60.0;
    params_gcs.mip_gap = 0.005;
    params_gcs.start_pos = start_pos;
    params_gcs.goal_pos = goal_pos;
    params_gcs.map_bounds = cfg.rrt_params.map_limits;

    [base_traj, gcs_info] = gcs_mosek(regions, start_pos, goal_pos, params_gcs);

    elapsed_gcs = toc(t0);

    if ~gcs_info.success
        fprintf('GCS规划失败!\n');
        traj = [];
        info = gcs_info;
        info.elapsed = elapsed_iris + elapsed_gcs;
        return;
    end

    fprintf('Step 3: 生成完整状态轨迹...\n');
    traj = interpolate_full_state(base_traj, cfg);

    info = gcs_info;
    info.elapsed = elapsed_iris + elapsed_gcs;
    info.iris_time = elapsed_iris;
    info.gcs_time = elapsed_gcs;
    info.n_regions = length(regions);

    out_file = fullfile(cfg.result_dir, 'gcs_result.mat');
    save(out_file, 'traj', 'info', 'regions', '-v7');
    fprintf('GCS完成: %d个路径点, 总耗时 %.2f s (MOSEK: %.2f s)\n', size(traj, 1), info.elapsed, info.gcs_time);
    fprintf('保存 -> %s\n', out_file);
end

function traj = interpolate_full_state(base_traj, cfg)
    N = size(base_traj, 1);

    start_rpy = cfg.q_start(4:6);
    goal_rpy = cfg.q_goal(4:6);
    start_joints = cfg.q_start(7:9);
    goal_joints = cfg.q_goal(7:9);

    traj = zeros(N, 9);
    traj(:, 1:3) = base_traj;

    for i = 1:N
        alpha = (i - 1) / (N - 1);

        rpy = (1 - alpha) * start_rpy + alpha * goal_rpy;
        joints = (1 - alpha) * start_joints + alpha * goal_joints;

        traj(i, 4:6) = rpy;
        traj(i, 7:9) = joints;
    end
end
