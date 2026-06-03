function run_compare()
%RUN_COMPARE  一键：RRT + TrajOpt + (Julia TSSOS) + 可视化
%
%   1. run_compare
%   2. julia run_plan.jl   (若尚无 tssos_result.mat)
%   3. compare_vis         (或本脚本自动调用)

    this_dir = fileparts(mfilename('fullpath'));
    cd(this_dir);

    fprintf('========== Step 1/3: RRT ==========\n');
    run_rrt();

    fprintf('\n========== Step 2/3: TrajOpt SCP ==========\n');
    run_trajopt('rrt');
    %run_trajopt();
    cfg = config_shared();
    copyfile(fullfile(cfg.result_dir, 'trajopt_result_rrt.mat'), ...
             fullfile(cfg.result_dir, 'trajopt_result.mat'));
    tssos_file = fullfile(cfg.result_dir, 'tssos_result.mat');

    if ~isfile(tssos_file)
        fprintf('\n========== Step 3/3: TSSOS (Julia) ==========\n');
        fprintf('请在终端执行:\n');
        fprintf('  cd "%s"\n', this_dir);
        fprintf('  julia run_plan.jl\n\n');
        fprintf('完成后运行: compare_vis\n');
        return;
    end


end
