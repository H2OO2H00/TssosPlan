function regions = iris_decompose(obstacles, bounds, start_pos, goal_pos, params)
%IRIS_DECOMPOSE  将自由空间分解为凸集 (修复版)

    if nargin < 5
        params = struct('max_regions', 100, 'min_volume', 0.001, 'max_iter', 50);
    end

    start_pos = start_pos(:);
    goal_pos = goal_pos(:);

    bounds_min = bounds(:, 1);
    bounds_max = bounds(:, 2);

    safe_margin = 0.12;
    start_goal_margin = 0.08;
    
    all_regions = [];
    
    start_region = create_small_region(start_pos, obstacles, start_goal_margin);
    start_region.id = 1;
    all_regions = [all_regions, start_region];
    
    goal_region = create_small_region(goal_pos, obstacles, start_goal_margin);
    goal_region.id = 2;
    all_regions = [all_regions, goal_region];
    
    bypass_points = [
        [-0.5, 0.6, 0]; [-0.5, -0.6, 0];
        [0, 0.7, 0]; [0, -0.7, 0];
        [0.3, 0.6, 0]; [0.3, -0.6, 0];
        [0.5, 0.7, 0]; [0.5, -0.7, 0];
        [0.7, 0.6, 0]; [0.7, -0.6, 0];
        [0.9, 0.7, 0]; [0.9, -0.7, 0];
        [1.1, 0.6, 0]; [1.1, -0.6, 0];
        [1.3, 0.7, 0]; [1.3, -0.7, 0];
        [1.5, 0.6, 0]; [1.5, -0.6, 0];
        [1.7, 0.5, 0]; [1.7, -0.5, 0];
        [1.8, 0.4, 0]; [1.8, -0.4, 0];
        
        [0.5, 0.6, 0.5]; [0.5, -0.6, 0.5];
        [0.5, 0.6, -0.5]; [0.5, -0.6, -0.5];
        [1.0, 0.7, 0.5]; [1.0, -0.7, 0.5];
        [1.0, 0.7, -0.5]; [1.0, -0.7, -0.5];
        [1.5, 0.6, 0.5]; [1.5, -0.6, 0.5];
        [1.5, 0.6, -0.5]; [1.5, -0.6, -0.5];
        
        [0.8, 0.5, 0.4]; [0.8, -0.5, 0.4];
        [0.8, 0.5, -0.4]; [0.8, -0.5, -0.4];
        [1.2, 0.5, 0.4]; [1.2, -0.5, 0.4];
        [1.2, 0.5, -0.4]; [1.2, -0.5, -0.4];
        
        [0.2, 0.5, 0.3]; [0.2, -0.5, 0.3];
        [1.8, 0.5, 0.3]; [1.8, -0.5, 0.3];
        
        [0.6, 0.4, 0.3]; [0.6, -0.4, 0.3];
        [1.4, 0.4, 0.3]; [1.4, -0.4, 0.3];
        
        [0.4, 0.5, 0.2]; [0.4, -0.5, 0.2];
        [1.6, 0.5, 0.2]; [1.6, -0.5, 0.2];
        
        [0.7, 0.6, 0.4]; [0.7, -0.6, 0.4];
        [1.3, 0.6, 0.4]; [1.3, -0.6, 0.4];
    ];
    
    for i = 1:size(bypass_points, 1)
        seed = bypass_points(i, :)';
        
        if ~is_inside_bounds(seed, bounds_min, bounds_max)
            continue;
        end
        
        if ~is_point_free(seed, obstacles, safe_margin * 0.05)
            continue;
        end
        
        is_new = true;
        for r = 1:length(all_regions)
            if norm(all_regions(r).center - seed) < 0.5
                is_new = false;
                break;
            end
        end
        
        if is_new
            region = create_region_around_point(seed, obstacles, safe_margin);
            if region.volume > params.min_volume
                region.id = length(all_regions) + 1;
                all_regions = [all_regions, region];
            end
        end
        
        if length(all_regions) >= params.max_regions
            break;
        end
    end
    
    if length(all_regions) < 10
        extra_points = [
            [0.2, 0.8, 0.2]; [0.2, -0.8, 0.2];
            [0.8, 0.8, 0.3]; [0.8, -0.8, 0.3];
            [1.2, 0.8, 0.3]; [1.2, -0.8, 0.3];
            [1.8, 0.8, 0.2]; [1.8, -0.8, 0.2];
            [1.0, 0.6, 0]; [1.0, -0.6, 0];
            [0.5, 0.5, 0]; [0.5, -0.5, 0];
            [1.5, 0.5, 0]; [1.5, -0.5, 0];
        ];
        
        for i = 1:size(extra_points, 1)
            seed = extra_points(i, :)';
            
            if ~is_point_free(seed, obstacles, safe_margin * 0.03)
                continue;
            end
            
            is_new = true;
            for r = 1:length(all_regions)
                if norm(all_regions(r).center - seed) < 0.4
                    is_new = false;
                    break;
                end
            end
            
            if is_new
                region = create_region_around_point(seed, obstacles, safe_margin);
                region.id = length(all_regions) + 1;
                all_regions = [all_regions, region];
            end
            
            if length(all_regions) >= params.max_regions
                break;
            end
        end
    end
    
    n_regions = length(all_regions);
    
    if n_regions == 0
        regions.center = (bounds_min + bounds_max) / 2;
        regions.A = [eye(3); -eye(3)];
        regions.b = [bounds_max; -bounds_min];
        regions.volume = prod(bounds_max - bounds_min);
        regions.adjacency = sparse(1, 1);
    else
        regions(n_regions) = struct('center', [], 'A', [], 'b', [], 'volume', 0, 'adjacency', []);
        for i = 1:n_regions
            regions(i).center = all_regions(i).center;
            regions(i).A = all_regions(i).A;
            regions(i).b = all_regions(i).b;
            regions(i).volume = all_regions(i).volume;
            regions(i).adjacency = sparse(1, n_regions);
        end

        for i = 1:n_regions
            for j = i+1:n_regions
                dist = norm(regions(i).center - regions(j).center);
                if dist < 3.0 && dist > 0.05
                    if (i == 1 && j == 2) || (i == 2 && j == 1)
                        continue;
                    end
                    
                    path_clear = true;
                    n_check = 15;
                    for k = 1:n_check
                        alpha = k / (n_check + 1);
                        point = (1 - alpha) * regions(i).center + alpha * regions(j).center;
                        if ~is_point_free(point, obstacles, safe_margin * 0.03)
                            path_clear = false;
                            break;
                        end
                    end
                    if path_clear
                        regions(i).adjacency(j) = 1;
                        regions(j).adjacency(i) = 1;
                    end
                end
            end
        end
    end
end

function flag = is_inside_bounds(pos, bounds_min, bounds_max)
    flag = all(pos >= bounds_min - 0.5) && all(pos <= bounds_max + 0.5);
end

function region = create_small_region(center, obstacles, safe_margin)
    region = struct();
    region.center = center;

    A = zeros(0, 3);
    b = [];

    n_obs = size(obstacles, 1);
    for i = 1:n_obs
        obs_c = obstacles(i, 1:3)';
        obs_r = obstacles(i, 4);
        
        dist = norm(center - obs_c);
        if dist > eps
            n = (center - obs_c) / dist;
            max_allowed = n' * obs_c + obs_r + safe_margin + 0.1;
            actual_value = n' * center;
            
            if actual_value > max_allowed
                max_allowed = actual_value + 0.05;
            end
            
            A = [A; n'];
            b = [b; max_allowed];
        end
    end
    
    max_dist = 0.25;
    directions = [
        1, 0, 0;
        -1, 0, 0;
        0, 1, 0;
        0, -1, 0;
        0, 0, 1;
        0, 0, -1;
    ];
    
    for i = 1:size(directions, 1)
        n = directions(i, :)';
        A = [A; n'];
        b = [b; n' * center + max_dist];
        
        A = [A; -n'];
        b = [b; -n' * center + max_dist];
    end

    region.A = A;
    region.b = b;
    
    if ~isempty(b)
        dists = b - A * center;
        dists(dists < 0.01) = 0.01;
        region.volume = prod(dists);
    else
        region.volume = 1.0;
    end
end

function region = create_region_around_point(center, obstacles, safe_margin)
    region = struct();
    region.center = center;

    A = zeros(0, 3);
    b = [];

    n_obs = size(obstacles, 1);
    for i = 1:n_obs
        obs_c = obstacles(i, 1:3)';
        obs_r = obstacles(i, 4);
        
        dist = norm(center - obs_c);
        if dist > eps
            n = (center - obs_c) / dist;
            max_allowed = n' * obs_c + obs_r + safe_margin + 0.15;
            actual_value = n' * center;
            
            if actual_value > max_allowed
                max_allowed = actual_value + 0.2;
            end
            
            A = [A; n'];
            b = [b; max_allowed];
        end
    end

    region.A = A;
    region.b = b;
    
    if ~isempty(b)
        dists = b - A * center;
        dists(dists < 0.01) = 0.01;
        region.volume = prod(dists);
    else
        region.volume = 1.0;
    end
end

function flag = is_point_free(pos, obstacles, margin)
    flag = true;
    n_obs = size(obstacles, 1);
    for i = 1:n_obs
        obs_c = obstacles(i, 1:3)';
        obs_r = obstacles(i, 4);
        dist = norm(pos - obs_c);
        if dist < obs_r + margin
            flag = false;
            return;
        end
    end
end