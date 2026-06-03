% debug_regions.m
cfg = config_shared();
regions = iris_decompose(cfg.obstacles, cfg.rrt_params.map_limits, ...
    cfg.q_start(1:3), cfg.q_goal(1:3), struct('max_regions', 30, 'min_volume', 0.05, 'max_iter', 50));

disp('凸集9和13之间的距离:');
disp(norm(regions(9).center - regions(13).center));

disp('连接矩阵:');
for i=1:length(regions)
    disp(['凸集', num2str(i), ': ', num2str(full(regions(i).adjacency))]);
end