% check_collision.m
cfg = config_shared();
load('results/gcs_result.mat');

disp('障碍物位置:');
disp(cfg.obstacles);

disp('检查轨迹点与障碍物的距离:');
obs_c = cfg.obstacles(1, 1:3);
obs_r = cfg.obstacles(1, 4);
min_dist = Inf;
min_idx = 0;

for i = 1:size(traj, 1)
    pos = traj(i, 1:3);
    dist = norm(pos - obs_c);
    fprintf('点%d: [%.3f, %.3f, %.3f] -> 距离障碍物: %.4f (安全距离: %.4f)\n', ...
        i, pos(1), pos(2), pos(3), dist, obs_r + cfg.trajopt_params.d_safe);
    if dist < min_dist
        min_dist = dist;
        min_idx = i;
    end
end

fprintf('\n最小距离: %.4f (在点%d)\n', min_dist, min_idx);
if min_dist > obs_r + cfg.trajopt_params.d_safe
    disp('路径安全，没有碰撞！');
else
    disp('路径与障碍物碰撞！');
end