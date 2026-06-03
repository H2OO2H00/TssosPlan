function [traj, info] = gcs_solve(regions, start_pos, goal_pos, params)
%GCS_SOLVE  求解GCS轨迹优化问题 (修复版)

    if nargin < 4
        params = struct('N_waypoints', 10, 'd_safe', 0.05);
    end

    info = struct();
    info.success = false;

    start_idx = find_containing_region(start_pos, regions);
    goal_idx = find_containing_region(goal_pos, regions);

    if isempty(start_idx)
        start_idx = find_nearest_region(start_pos, regions);
        fprintf('GCS: 起点不在凸集内，使用最近区域 %d\n', start_idx);
    end
    
    if isempty(goal_idx)
        goal_idx = find_nearest_region(goal_pos, regions);
        fprintf('GCS: 终点不在凸集内，使用最近区域 %d\n', goal_idx);
    end

    if isempty(start_idx) || isempty(goal_idx)
        fprintf('GCS: 无法找到起点或终点所在区域\n');
        traj = [];
        return;
    end

    [path_regions, path_cost] = find_shortest_path(regions, start_idx, goal_idx);

    if isempty(path_regions)
        fprintf('GCS: 无法找到连接起点和终点的路径\n');
        traj = [];
        return;
    end

    fprintf('GCS: 找到路径经过 %d 个凸集\n', length(path_regions));

    [traj, opt_info] = optimize_trajectory_through_regions(regions, path_regions, start_pos, goal_pos, params);

    info.success = ~isempty(traj);
    info.path_regions = path_regions;
    info.path_cost = path_cost;
    info.n_regions = length(path_regions);
    info.opt_info = opt_info;
end

function idx = find_containing_region(pos, regions)
    idx = [];
    pos = pos(:);
    tolerance = 0.15;
    
    for i = 1:length(regions)
        violations = regions(i).A * pos - regions(i).b;
        if all(violations <= tolerance)
            idx = i;
            return;
        end
    end
end

function idx = find_nearest_region(pos, regions)
    idx = [];
    min_dist = Inf;
    pos = pos(:);
    
    for i = 1:length(regions)
        dist = norm(regions(i).center - pos);
        if dist < min_dist
            min_dist = dist;
            idx = i;
        end
    end
end

function [path, cost] = find_shortest_path(regions, start_idx, goal_idx)
    n = length(regions);
    adj = cell(n, 1);
    for i = 1:n
        adj{i} = find(regions(i).adjacency);
    end

    dist = Inf(n, 1);
    dist(start_idx) = 0;
    prev = zeros(n, 1);
    visited = false(n, 1);

    for iter = 1:n
        temp_dist = dist;
        temp_dist(visited) = Inf;
        [d, u] = min(temp_dist);
        
        if dist(u) == Inf
            break;
        end

        visited(u) = true;

        if u == goal_idx
            break;
        end

        neighbors = adj{u};
        for v = neighbors
            edge_cost = norm(regions(u).center - regions(v).center);
            alt = dist(u) + edge_cost;
            if alt < dist(v)
                dist(v) = alt;
                prev(v) = u;
            end
        end
    end

    if dist(goal_idx) == Inf
        path = [];
        cost = Inf;
        return;
    end

    path = [];
    current = goal_idx;
    while current ~= 0
        path = [current, path];
        current = prev(current);
    end

    cost = dist(goal_idx);
end

function [traj, opt_info] = optimize_trajectory_through_regions(regions, path_regions, start_pos, goal_pos, params)
    n_regions = length(path_regions);
    N = params.N_waypoints;

    waypoints_per_region = max(2, floor(N / n_regions));

    traj = [];
    opt_info = struct();
    opt_info.success = true;

    current_pos = start_pos(:);

    for r = 1:n_regions
        region_idx = path_regions(r);
        region = regions(region_idx);

        if r == n_regions
            target_pos = goal_pos(:);
        else
            next_region = regions(path_regions(r + 1));
            target_pos = find_region_intersection(region, next_region);
        end

        if isempty(target_pos)
            target_pos = region.center;
        end

        n_pts = waypoints_per_region;
        if r == n_regions
            remaining = N - size(traj, 1) - 2;
            n_pts = max(2, remaining);
        end

        for k = 1:n_pts
            alpha = k / (n_pts + 1);
            pos = (1 - alpha) * current_pos + alpha * target_pos;

            pos = project_to_region(pos, region);

            if r > 1 || k > 1
                traj = [traj; pos'];
            end
        end

        current_pos = pos;
    end

    traj = [start_pos; traj; goal_pos];

    traj = smooth_trajectory(traj, params);

    traj = ensure_collision_free(traj, params);

    opt_info.method = 'convex_relaxation';
    opt_info.cost = compute_trajectory_cost(traj);
end

function traj = ensure_collision_free(traj, params)
    obs = params.obstacles;
    d_safe = params.d_safe;
    
    if ~exist('obs', 'var') || isempty(obs)
        return;
    end
    
    N = size(traj, 1);
    collision_found = false;
    original_traj = traj;
    
    for iter = 1:10
        collision_found = false;
        
        for i = 1:N
            pos = traj(i, 1:3);
            for j = 1:size(obs, 1)
                c = obs(j, 1:3);
                r = obs(j, 4) + d_safe + 0.05;
                dist = norm(pos - c);
                if dist < r
                    collision_found = true;
                    dir = (pos - c) / max(dist, eps);
                    traj(i, 1:3) = c + (r + 0.03) * dir;
                end
            end
        end
        
        traj = smooth_trajectory_simple(traj);
        
        if ~collision_found
            break;
        end
    end
    
    traj(1, :) = original_traj(1, :);
    traj(end, :) = original_traj(end, :);
end

function traj = smooth_trajectory_simple(traj)
    N = size(traj, 1);
    if N <= 3
        return;
    end
    
    for iter = 1:3
        for i = 2:N-1
            traj(i, :) = 0.25 * traj(i-1, :) + 0.5 * traj(i, :) + 0.25 * traj(i+1, :);
        end
    end
end

function traj = smooth_trajectory(traj, params)
    N = size(traj, 1);
    if N <= 3
        return;
    end

    weights = ones(N, 1);
    weights([1, N]) = 100;

    for iter = 1:5
        for i = 2:N-1
            traj(i, :) = weights(i-1) * traj(i-1, :) + ...
                         2 * weights(i) * traj(i, :) + ...
                         weights(i+1) * traj(i+1, :);
            traj(i, :) = traj(i, :) / (weights(i-1) + 2 * weights(i) + weights(i+1));
        end
    end
end

function intersection = find_region_intersection(r1, r2)
    A_combined = [r1.A; r2.A];
    b_combined = [r1.b; r2.b];

    if all(A_combined * r1.center <= b_combined + 0.15)
        intersection = r1.center;
        return;
    end

    if all(A_combined * r2.center <= b_combined + 0.15)
        intersection = r2.center;
        return;
    end

    mid_point = (r1.center + r2.center) / 2;
    
    if all(A_combined * mid_point <= b_combined + 0.15)
        intersection = mid_point;
        return;
    end

    t = 0.5;
    for iter = 1:10
        test_point = (1 - t) * r1.center + t * r2.center;
        violations = A_combined * test_point - b_combined;
        if all(violations <= 0.15)
            intersection = test_point;
            return;
        end
        t = t * 0.8;
    end

    intersection = r1.center;
end

function pos = project_to_region(pos, region)
    pos = pos(:);
    max_iter = 20;
    
    for iter = 1:max_iter
        violations = region.A * pos - region.b;
        violating = find(violations > 0.01);

        if isempty(violating)
            break;
        end

        total_proj = zeros(3, 1);
        for i = violating'
            normal = region.A(i, :)';
            normal_norm = norm(normal);
            if normal_norm > eps
                proj = (violations(i) + 0.01) * normal / (normal_norm^2);
                total_proj = total_proj + proj;
            end
        end
        
        pos = pos - total_proj;
        
        if norm(total_proj) < 1e-6
            break;
        end
    end
end

function cost = compute_trajectory_cost(traj)
    cost = 0;
    for i = 2:size(traj, 1)
        cost = cost + norm(traj(i, :) - traj(i-1, :));
    end
end