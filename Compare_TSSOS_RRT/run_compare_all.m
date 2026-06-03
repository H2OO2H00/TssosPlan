function run_compare_all()
%RUN_COMPARE_ALL  一键运行所有方法对比: RRT + GCS + TSSOS

    this_dir = fileparts(mfilename('fullpath'));
    cd(this_dir);

    addpath(this_dir);
    addpath(fullfile(this_dir, 'gcs'));

    cfg = config_shared();

    if ~exist(cfg.result_dir, 'dir')
        mkdir(cfg.result_dir);
    end

    fprintf('\n================================================================================\n');
    fprintf('  完整对比: RRT + GCS + TSSOS\n');
    fprintf('================================================================================\n');

    fprintf('\n========== Step 1/3: RRT ==========\n');
    t_rrt = tic;
    run_rrt();
    time_rrt = toc(t_rrt);
    fprintf('RRT总耗时: %.3f s\n', time_rrt);

    fprintf('\n========== Step 2/3: GCS ==========\n');
    t_gcs = tic;
    run_gcs();
    time_gcs = toc(t_gcs);
    fprintf('GCS总耗时: %.3f s\n', time_gcs);

    tssos_file = fullfile(cfg.result_dir, 'tssos_result.mat');
    time_tssos = NaN;
    if ~isfile(tssos_file)
        fprintf('\n========== Step 3/3: TSSOS (Julia) ==========\n');
        fprintf('请在终端执行:\n');
        fprintf('  cd "%s"\n', this_dir);
        fprintf('  julia run_plan.jl\n\n');
        fprintf('完成后运行: compare_vis_all\n');
    else
        try
            data = matfile(tssos_file);
            vars = who(data);
            if any(strcmp(vars, 'info'))
                tmp = load(tssos_file, 'info');
                if isfield(tmp.info, 'elapsed')
                    time_tssos = tmp.info.elapsed;
                end
            end
        catch
            time_tssos = NaN;
        end
    end

    times = struct();
    times.rrt = time_rrt;
    times.gcs = time_gcs;
    times.tssos = time_tssos;

    fprintf('\n========== 可视化对比 ==========\n');
    compare_vis_all(times);
end
