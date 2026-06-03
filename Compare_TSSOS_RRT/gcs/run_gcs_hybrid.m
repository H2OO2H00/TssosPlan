%RUN_GCS_HYBRID  运行GCS并保存基座路径（用于混合方法）
%
%   只优化基座位置，保存结果供TSSOS使用

    this_dir = fileparts(mfilename('fullpath'));
    parent_dir = fileparts(this_dir);
    cd(parent_dir);

    addpath(parent_dir);
    addpath(this_dir);

    cfg = config_shared();

    if ~exist(cfg.result_dir, 'dir')
        mkdir(cfg.result_dir);
    end

    fprintf('\n========== GCS Base Path Planning ==========\n');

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
        return;
    end

    fprintf('Step 3: 保存基座路径...\n');
    
    gcs_time = elapsed_iris + elapsed_gcs;
    
    out_file = fullfile(cfg.result_dir, 'gcs_base_path.mat');
    save(out_file, 'base_traj', 'gcs_time', 'regions', '-v7');
    
    fprintf('GCS完成: %d个路径点, 总耗时 %.2f s\n', size(base_traj, 1), gcs_time);
    fprintf('保存 -> %s\n', out_file);
