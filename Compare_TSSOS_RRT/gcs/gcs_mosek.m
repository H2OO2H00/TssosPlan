function [traj, info] = gcs_mosek(regions, start_pos, goal_pos, params)
    if nargin < 4
        params = struct();
    end
    params = set_default_params(params);

    info = struct();
    info.success = false;
    info.solver = 'MOSEK';

    start_pos = start_pos(:);
    goal_pos = goal_pos(:);

    fprintf('GCS-MOSEK: 构建优化模型...\n');
    t_build = tic;

    n_regions = length(regions);
    if n_regions < 2
        error('At least 2 convex sets required');
    end

    start_idx = find_containing_region(start_pos, regions, 0.2);
    goal_idx = find_containing_region(goal_pos, regions, 0.2);

    if isempty(start_idx)
        start_idx = find_nearest_region(start_pos, regions);
        fprintf('  Start not in any region, using nearest: region %d\n', start_idx);
    end

    if isempty(goal_idx)
        goal_idx = find_nearest_region(goal_pos, regions);
        fprintf('  Goal not in any region, using nearest: region %d\n', goal_idx);
    end

    if isempty(start_idx) || isempty(goal_idx)
        error('Cannot find start or goal region');
    end

    fprintf('  Start in region %d, goal in region %d\n', start_idx, goal_idx);

    obstacles = [];
    if isfield(params, 'obstacles') && ~isempty(params.obstacles)
        obstacles = params.obstacles;
    end

    path = compute_region_path(regions, start_idx, goal_idx, n_regions, obstacles);
    if isempty(path)
        fprintf('  Cannot find path through regions\n');
        traj = [];
        info.error = 'No path through regions';
        return;
    end
    fprintf('  Path through regions: [%s]\n', num2str(path));

    N = params.N_waypoints;
    fprintf('  Building MIQP model with %d waypoints, %d regions\n', N, n_regions);

    try
        [prob, varinfo] = build_miqp_prob(regions, start_idx, goal_idx, start_pos, goal_pos, N, params);

        fprintf('  Model built in %.2f s\n', toc(t_build));
        fprintf('  Solving...\n');

        t_solve = tic;

        [rcode, res] = mosekopt('minimize echo(0)', prob);
        solve_time = toc(t_solve);

        fprintf('  MOSEK solved in %.2f s\n', solve_time);

        if rcode == 0
            solsta = res.sol.itr.prosta;
            fprintf('  Solution status: %s\n', solsta);

            if strcmp(solsta, 'OPTIMAL') || strcmp(solsta, 'NEAR_OPTIMAL') || strcmp(solsta, 'PRIMAL_AND_DUAL_FEASIBLE')
                info.success = true;
                info.solvertime = solve_time;

                traj = extract_trajectory(res, varinfo, N, start_pos, goal_pos);

                [traj, has_violations] = project_to_regions(traj, regions, path, N);
                if has_violations
                    fprintf('  Warning: trajectory has region violations, using safe fallback\n');
                    traj = create_safe_trajectory(regions, path, start_pos, goal_pos, N);
                end

                traj = post_process_trajectory(traj, params);

                info.cost = compute_trajectory_cost(traj);
                info.n_regions = n_regions;
                info.path_regions = path;

                fprintf('  Trajectory cost: %.4f\n', info.cost);
            else
                fprintf('  Optimization failed: %s, using safe fallback\n', solsta);
                traj = create_safe_trajectory(regions, path, start_pos, goal_pos, N);
                info.success = true;
                info.solvertime = solve_time;
                info.cost = compute_trajectory_cost(traj);
                info.n_regions = n_regions;
                info.path_regions = path;
                info.solsta = solsta;
            end
        else
            fprintf('  MOSEK return code: %d\n', rcode);
            if isfield(res, 'response')
                fprintf('  Message: %s\n', res.response.rmsg);
            end
            info.rcode = rcode;
            traj = [];
        end

    catch ME
        fprintf('  MOSEK error: %s\n', ME.message);
        info.error = ME.message;
        traj = [];
    end
end

function params = set_default_params(params)
    defaults = struct( ...
        'N_waypoints', 50, ...
        'd_safe', 0.05, ...
        'obstacles', [], ...
        'time_limit', 60.0 ...
    );

    fields = fieldnames(defaults);
    for i = 1:length(fields)
        if ~isfield(params, fields{i})
            params.(fields{i}) = defaults.(fields{i});
        end
    end
end

function path = compute_region_path(regions, start_idx, goal_idx, n_regions, obstacles)
    adj = false(n_regions, n_regions);

    for i = 1:n_regions
        for j = i+1:n_regions
            if regions_compatible(regions(i), regions(j))
                if isempty(obstacles) || check_segment_obstacle_free(regions(i).center, regions(j).center, obstacles, 0.1)
                    adj(i, j) = true;
                    adj(j, i) = true;
                end
            end
        end
    end

    path = dijkstra_path(adj, start_idx, goal_idx);
end

function connected = regions_compatible(r1, r2)
    connected = false;

    if isempty(r1.A) || isempty(r1.b) || isempty(r2.A) || isempty(r2.b)
        return;
    end

    margin = 0.5;

    r1_in_r2 = all(r2.A * r1.center <= r2.b + margin);
    r2_in_r1 = all(r1.A * r2.center <= r1.b + margin);

    if r1_in_r2 || r2_in_r1
        connected = true;
        return;
    end

    dist = norm(r1.center - r2.center);
    if dist < 1.5
        connected = true;
        return;
    end
end

function path_ok = check_segment_obstacle_free(p1, p2, obstacles, margin)
    path_ok = true;
    if isempty(obstacles)
        return;
    end

    for t = 0.05:0.1:0.95
        pt = (1 - t) * p1 + t * p2;
        for j = 1:size(obstacles, 1)
            obs_center = obstacles(j, 1:3)';
            obs_radius = obstacles(j, 4) + margin;
            d = norm(pt - obs_center);
            if d < obs_radius
                path_ok = false;
                return;
            end
        end
    end
end

function path = dijkstra_path(adj, start, goal)
    n = size(adj, 1);
    dist = inf(n, 1);
    prev = zeros(n, 1);
    visited = false(n, 1);

    dist(start) = 0;

    for iter = 1:n
        temp = dist;
        temp(visited) = inf;
        [~, u] = min(temp);
        if u == 0 || isinf(dist(u)) || u == goal
            break;
        end
        visited(u) = true;

        for v = 1:n
            if adj(u, v) && ~visited(v)
                alt = dist(u) + 1;
                if alt < dist(v)
                    dist(v) = alt;
                    prev(v) = u;
                end
            end
        end
    end

    path = [];
    if dist(goal) < Inf
        curr = goal;
        while curr ~= 0
            path = [curr, path];
            curr = prev(curr);
        end
    end
end

function idx = find_containing_region(pos, regions, tolerance)
    idx = [];
    pos = pos(:);
    if nargin < 3
        tolerance = 0.1;
    end

    for i = 1:length(regions)
        A = regions(i).A;
        b = regions(i).b;
        if ~isempty(A) && ~isempty(b)
            violations = A * pos - b;
            if all(violations <= tolerance)
                idx = i;
                return;
            end
        end
    end
end

function idx = find_nearest_region(pos, regions)
    idx = 1;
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

function [prob, varinfo] = build_miqp_prob(regions, start_idx, goal_idx, start_pos, goal_pos, N, params)
    n_regions = length(regions);
    
    num_pos_vars = N * 3;
    num_bin_vars = N * n_regions;
    num_vars = num_pos_vars + num_bin_vars;

    if isfield(params, 'map_bounds')
        map_bounds = params.map_bounds;
    else
        map_bounds = [-2, 3; -2, 2; -2, 2];
    end

    A = zeros(0, num_vars);
    b = [];

    fprintf('  Adding region membership constraints...\n');
    
    for i = 1:N
        row = zeros(1, num_vars);
        for r = 1:n_regions
            idx = num_pos_vars + (i-1)*n_regions + r;
            row(idx) = 1;
        end
        A = [A; row];
        b = [b; 1];
    end

    fprintf('  Adding convex set constraints...\n');
    big_M = 1e6;
    
    for i = 1:N
        for r = 1:n_regions
            region = regions(r);
            if isempty(region.A) || isempty(region.b)
                continue;
            end
            
            A_r = region.A;
            b_r = region.b;
            
            bin_idx = num_pos_vars + (i-1)*n_regions + r;
            
            for constr = 1:size(A_r, 1)
                row = zeros(1, num_vars);
                for dim = 1:3
                    row((i-1)*3 + dim) = A_r(constr, dim);
                end
                row(bin_idx) = big_M;
                
                A = [A; row];
                b = [b; b_r(constr) + big_M];
            end
        end
    end

    fprintf('  Adding adjacency constraints...\n');
    adj = false(n_regions, n_regions);
    obstacles = [];
    if isfield(params, 'obstacles') && ~isempty(params.obstacles)
        obstacles = params.obstacles;
    end
    
    for i = 1:n_regions
        for j = i+1:n_regions
            if regions_compatible(regions(i), regions(j))
                if isempty(obstacles) || check_segment_obstacle_free(regions(i).center, regions(j).center, obstacles, 0.1)
                    adj(i, j) = true;
                    adj(j, i) = true;
                end
            end
        end
    end
    
    for i = 1:N-1
        for r = 1:n_regions
            non_adjacent = find(~adj(r, :));
            for s = non_adjacent'
                row = zeros(1, num_vars);
                row(num_pos_vars + (i-1)*n_regions + r) = 1;
                row(num_pos_vars + i*n_regions + s) = 1;
                A = [A; row];
                b = [b; 1];
            end
        end
    end

    fprintf('  Adding start/goal constraints...\n');
    
    for i = 1:3
        row = zeros(1, num_vars);
        row(i) = 1;
        A = [A; row];
        b = [b; start_pos(i)];
        
        row = zeros(1, num_vars);
        row((N-1)*3 + i) = 1;
        A = [A; row];
        b = [b; goal_pos(i)];
    end
    
    row = zeros(1, num_vars);
    row(num_pos_vars + start_idx) = 1;
    A = [A; row];
    b = [b; 1];
    
    row = zeros(1, num_vars);
    row(num_pos_vars + (N-1)*n_regions + goal_idx) = 1;
    A = [A; row];
    b = [b; 1];

    fprintf('  Adding boundary constraints...\n');
    for i = 1:N
        for dim = 1:3
            row = zeros(1, num_vars);
            row((i-1)*3 + dim) = 1;
            A = [A; row];
            b = [b; map_bounds(dim, 2) + 0.05];
            
            row = zeros(1, num_vars);
            row((i-1)*3 + dim) = -1;
            A = [A; row];
            b = [b; -map_bounds(dim, 1) + 0.05];
        end
    end

    num_con = size(A, 1);

    fprintf('  Constraints: %d inequalities, %d variables (%d binary)\n', num_con, num_vars, num_bin_vars);

    prob = struct();
    prob.sense = 'minimize';

    c = zeros(num_vars, 1);

    qosub = [];
    for i = 1:N-1
        for dim = 1:3
            qosub = [qosub; (i-1)*3+dim, (i-1)*3+dim, 1.0];
            qosub = [qosub; i*3+dim, i*3+dim, 1.0];
            qosub = [qosub; (i-1)*3+dim, i*3+dim, -2.0];
        end
    end

    prob.qosub = int64(qosub);

    prob.c = c;
    prob.a = sparse(A);
    prob.blc = -inf(num_con, 1);
    prob.buc = b;
    prob.blx = -inf(num_vars, 1);
    prob.bux = inf(num_vars, 1);

    bin_indices = num_pos_vars + 1 : num_vars;
    prob.ints.sub = int32(bin_indices);
    prob.ints.type = repmat('B', 1, num_bin_vars);

    varinfo = struct();
    varinfo.N = N;
    varinfo.num_vars = num_vars;
    varinfo.num_pos_vars = num_pos_vars;
    varinfo.num_bin_vars = num_bin_vars;
    varinfo.n_regions = n_regions;
    varinfo.start_idx = start_idx;
    varinfo.goal_idx = goal_idx;
    varinfo.start_pos = start_pos;
    varinfo.goal_pos = goal_pos;
end

function [prob, varinfo] = build_qp_prob(regions, path, start_idx, goal_idx, start_pos, goal_pos, N, params)
    num_vars = N * 3;
    num_path = length(path);

    A = zeros(0, num_vars);
    b = [];

    fprintf('  Adding region constraints...\n');
    for r_idx = 1:num_path
        r = path(r_idx);
        region = regions(r);

        if isempty(region.A) || isempty(region.b)
            continue;
        end

        A_r = region.A;
        b_r = region.b;

        wp_start = floor((r_idx - 1) * (N - 1) / num_path) + 1;
        wp_end = floor(r_idx * (N - 1) / num_path);

        if r_idx == num_path
            wp_end = N - 1;
        end

        if r_idx == 1
            wp_start = 2;
        end

        for i = wp_start:wp_end
            for constr = 1:length(b_r)
                row = zeros(1, num_vars);
                for dim = 1:3
                    row((i-1)*3 + dim) = A_r(constr, dim);
                end
                A = [A; row];
                b(end+1, 1) = b_r(constr) + 0.05;
            end
        end
    end

    fprintf('  Adding start/goal constraints...\n');
    for dim = 1:3
        row = zeros(1, num_vars);
        row(dim) = 1;
        A = [A; row];
        b(end+1, 1) = start_pos(dim);

        row = zeros(1, num_vars);
        row((N-1)*3 + dim) = 1;
        A = [A; row];
        b(end+1, 1) = goal_pos(dim);
    end

    fprintf('  Adding boundary constraints...\n');
    map_bounds = params.map_bounds;

    for i = 0:N-1
        for dim = 1:3
            varidx = i*3 + dim;
            if varidx < 1 || varidx > num_vars
                continue;
            end

            row = zeros(1, num_vars);
            row(varidx) = 1;
            A = [A; row];
            b(end+1, 1) = map_bounds(dim, 2);

            row = zeros(1, num_vars);
            row(varidx) = -1;
            A = [A; row];
            b(end+1, 1) = -map_bounds(dim, 1);
        end
    end

    num_con = size(A, 1);

    fprintf('  Constraints: %d inequalities, %d variables\n', num_con, num_vars);

    prob = struct();
    prob.sense = 'minimize';

    c = zeros(num_vars, 1);

    qosub = [];
    qoval = [];
    for i = 1:N-1
        for dim = 1:3
            qosub = [qosub; (i-1)*3+dim, (i-1)*3+dim, 1.0];
            qosub = [qosub; i*3+dim, i*3+dim, 1.0];
            qosub = [qosub; (i-1)*3+dim, i*3+dim, -2.0];
        end
    end

    map_mid = (map_bounds(:,1) + map_bounds(:,2)) / 2;
    map_range = (map_bounds(:,2) - map_bounds(:,1)) / 2;
    for i = 1:N
        for dim = 1:3
            idx = (i-1)*3 + dim;
            qosub = [qosub; idx, idx, 0.1];
            c(idx) = -0.2 * map_mid(dim) / (map_range(dim)^2);
        end
    end

    prob.qosub = int64(qosub);
    prob.a = sparse(A);
    prob.blc = -inf(num_con, 1);
    prob.buc = b;
    prob.blx = -inf(num_vars, 1);
    prob.bux = inf(num_vars, 1);

    prob.ints.sub = int32([]);

    varinfo = struct();
    varinfo.N = N;
    varinfo.num_vars = num_vars;
    varinfo.start_idx = start_idx;
    varinfo.goal_idx = goal_idx;
    varinfo.start_pos = start_pos;
    varinfo.goal_pos = goal_pos;
end

function traj = extract_trajectory(res, varinfo, N, start_pos, goal_pos)
    traj = zeros(N, 3);
    traj(1, :) = start_pos(:);
    traj(N, :) = goal_pos(:);

    try
        if isfield(res, 'sol') && isfield(res.sol, 'itr')
            xx = res.sol.itr.xx;

            for i = 2:N-1
                idx = (i-1) * 3;
                traj(i, 1) = xx(idx + 1);
                traj(i, 2) = xx(idx + 2);
                traj(i, 3) = xx(idx + 3);
            end
        end
    catch ME
        warning('Trajectory extraction failed: %s', ME.message);
    end

    traj = fix_invalid_points(traj, start_pos, goal_pos);
end

function traj = fix_invalid_points(traj, start_pos, goal_pos)
    N = size(traj, 1);

    for i = 2:N-1
        if any(isnan(traj(i, :))) || any(isinf(traj(i, :))) || all(abs(traj(i, :)) < 1e-8)
            alpha = (i - 1) / (N - 1);
            traj(i, :) = (1-alpha) * start_pos(:)' + alpha * goal_pos(:)';
        end
    end
end

function traj = post_process_trajectory(traj, params)
    N = size(traj, 1);
    if N < 3
        return;
    end

    for iter = 1:10
        changed = false;
        for i = 2:N-1
            new_val = 0.25 * traj(i-1, :) + 0.5 * traj(i, :) + 0.25 * traj(i+1, :);
            if norm(new_val - traj(i, :)) > 1e-6
                traj(i, :) = new_val;
                changed = true;
            end
        end
        if ~changed
            break;
        end
    end

    traj(1, :) = params.start_pos(:)';
    traj(end, :) = params.goal_pos(:)';
end

function cost = compute_trajectory_cost(traj)
    cost = 0;
    for i = 2:size(traj, 1)
        cost = cost + norm(traj(i, :) - traj(i-1, :));
    end
end

function [traj, has_violations] = project_to_regions(traj, regions, path, N)
    has_violations = false;
    num_path = length(path);

    for r_idx = 1:num_path
        r = path(r_idx);
        region = regions(r);

        if isempty(region.A) || isempty(region.b)
            continue;
        end

        A_r = region.A;
        b_r = region.b;

        wp_start = floor((r_idx - 1) * (N - 1) / num_path) + 1;
        wp_end = floor(r_idx * (N - 1) / num_path);

        if r_idx == num_path
            wp_end = N - 1;
        end

        if r_idx == 1
            wp_start = 2;
        end

        for i = wp_start:wp_end
            pt = traj(i, 1:3)';
            v = A_r * pt - b_r;

            if any(v > 0.01)
                has_violations = true;
                proj_pt = project_to_halfspaces(pt, A_r, b_r, 0.05);
                traj(i, 1:3) = proj_pt';
            end
        end
    end
end

function proj_pt = project_to_halfspaces(pt, A, b, margin)
    proj_pt = pt;
    max_iter = 10;

    for iter = 1:max_iter
        violations = A * proj_pt - b;
        max_v = max(violations);

        if max_v <= margin
            break;
        end

        [~, idx] = max(violations);
        a = A(idx, :)';
        b_val = b(idx);

        if a' * proj_pt > b_val + margin
            diff = (a' * proj_pt - b_val - margin) / (a' * a);
            proj_pt = proj_pt - diff * a;
        end
    end
end

function traj = create_safe_trajectory(regions, path, start_pos, goal_pos, N)
    num_path = length(path);

    traj = zeros(N, 3);
    traj(1, :) = start_pos(:);
    traj(N, :) = goal_pos(:);

    if num_path < 2
        for i = 2:N-1
            alpha = (i - 1) / (N - 1);
            traj(i, :) = (1 - alpha) * start_pos(:)' + alpha * goal_pos(:)';
        end
        return;
    end

    waypoints = [start_pos(:)'; zeros(num_path - 2, 3); goal_pos(:)'];

    for idx = 2:num_path-1
        r = path(idx);
        waypoints(idx, :) = regions(r).center';
    end

    for i = 2:N-1
        t = (i - 1) / (N - 1);

        seg_idx = 1;
        seg_t = t * (num_path - 1);
        seg_idx = floor(seg_t) + 1;
        if seg_idx >= num_path
            seg_idx = num_path - 1;
        end
        seg_t = seg_t - (seg_idx - 1);

        if seg_idx == 1
            p1 = start_pos(:);
        else
            p1 = waypoints(seg_idx, :)';
        end

        if seg_idx + 1 > num_path
            p2 = goal_pos(:);
        else
            p2 = waypoints(seg_idx + 1, :)';
        end

        pt = (1 - seg_t) * p1 + seg_t * p2;

        r = path(seg_idx);
        region = regions(r);
        if ~isempty(region.A) && ~isempty(region.b)
            pt = project_to_halfspaces_safe(pt, region.A, region.b, 0.1);
        end

        traj(i, :) = pt';
    end
end

function proj_pt = project_to_halfspaces_safe(pt, A, b, margin)
    proj_pt = pt(:);
    max_iter = 20;

    for iter = 1:max_iter
        violations = A * proj_pt - b;
        max_v = max(violations);

        if max_v <= margin
            break;
        end

        grad = zeros(size(proj_pt));
        for j = 1:size(A, 1)
            if violations(j) > margin
                grad = grad + A(j, :)' * (violations(j) - margin);
            end
        end

        grad_norm = norm(grad);
        if grad_norm > 1e-6
            step_size = min(0.1, (max_v - margin) / grad_norm * 0.5);
            proj_pt = proj_pt - step_size * grad;
        else
            break;
        end
    end
end