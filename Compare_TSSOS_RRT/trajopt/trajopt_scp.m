function [X_opt, info] = trajopt_scp(cfg, init_mode)
%TRAJOPT_SCP  序列凸优化 TrajOpt 主循环

    if nargin < 2 || isempty(init_mode)
        init_mode = cfg.trajopt_params.init_mode;
    end

    tp = cfg.trajopt_params;
    sys = build_sys(cfg);

    addpath(fileparts(mfilename('fullpath')));

    X = trajopt_init_guess(cfg, init_mode);
    N = size(X, 1);
    info = struct();
    info.init_mode = init_mode;
    info.history = [];
    info.converged = false;
    info.collision_free = false;
    info.best_collision = -Inf;
    info.best_X = [];

    fprintf('TrajOpt SCP: N=%d, init=%s\n', N, init_mode);
    fprintf('Max iterations: %d, Tolerance: %.1e\n', tp.max_scp_iter, tp.tol);

    augLag = struct();
    augLag.lambda = [];
    augLag.mu = 10;
    augLag.use_al = true;

    for iter = 1:tp.max_scp_iter
        if iter <= 5
            phase = 1;
            use_col = false;
            trust_sc = min(0.8, 0.4 + 0.1 * iter);
            penalty_weight = 0;
        elseif iter <= 20
            phase = 2;
            use_col = true;
            trust_sc = min(0.9, 0.5 + 0.03 * (iter - 5));
            penalty_weight = 100 + 50 * (iter - 5);
            augLag.mu = 15 + 5 * (iter - 5);
        else
            phase = 3;
            use_col = true;
            trust_sc = min(1.0, 0.6 + 0.01 * (iter - 20));
            penalty_weight = 500;
            augLag.mu = 50;
        end

        fprintf('\n  [Phase %d] Iter %2d/%d, trust=%.3f, penalty=%d, mu=%.1f\n', ...
            phase, iter, tp.max_scp_iter, trust_sc, penalty_weight, augLag.mu);

        [H, f, Aeq, beq, Aineq, bineq, lb, ub] = trajopt_build_qp_stable(X, cfg, sys, use_col, trust_sc, penalty_weight);

        n_con = size(Aineq, 1);
        z_ref = X(:);

        if use_col && n_con > 0
            violation_ref = max(0, -Aineq * z_ref + bineq);

            if augLag.use_al && ~isempty(augLag.lambda) && length(augLag.lambda) == n_con
                penalty_grad = zeros(size(f));
                for i = 1:n_con
                    if violation_ref(i) > 0
                        ai = Aineq(i, :)';
                        penalty_grad = penalty_grad + (augLag.lambda(i) * augLag.mu * ai * violation_ref(i));
                    end
                end
                f = f + penalty_grad;
            end
        end

        options = optimset('Display', 'off', 'MaxIter', 5000, 'TolFun', 1e-8);
        [z_new, fval, exitflag] = quadprog(H, f, -Aineq, -bineq, Aeq, beq, lb, ub, z_ref, options);

        if exitflag <= 0
            fprintf('  -> QP failed (exitflag=%d), keeping current solution\n', exitflag);

            d_check = state_to_data_local(X);
            coll_check = check_collision_local(d_check, sys, 0.0);

            if coll_check.min_margin > info.best_collision
                info.best_collision = coll_check.min_margin;
                info.best_X = X;
            end

            if iter < tp.max_scp_iter
                trust_sc = trust_sc * 0.8;
                continue;
            else
                break;
            end
        end

        X_new = reshape(z_new, 9, N)';
        delta = max(abs(X_new(:) - X(:)));
        cost = traj_cost(X_new, cfg);
        info.history = [info.history; iter, delta, cost];

        d_check = state_to_data_local(X_new);
        coll_check = check_collision_local(d_check, sys, 0.0);

        fprintf('  -> delta=%.4e, cost=%.4e, margin=%.4f, violations=%d\n', ...
            delta, cost, coll_check.min_margin, coll_check.violations);

        if coll_check.min_margin > info.best_collision || ...
           (coll_check.min_margin == info.best_collision && cost < traj_cost(info.best_X, cfg))
            info.best_collision = coll_check.min_margin;
            info.best_X = X_new;
        end

        if use_col && n_con > 0 && exitflag > 0
            new_violation = max(0, -Aineq * z_new + bineq);

            if isempty(augLag.lambda) || length(augLag.lambda) ~= n_con
                augLag.lambda = zeros(n_con, 1);
            end

            for i = 1:n_con
                if new_violation(i) > 0
                    reduction_ratio = new_violation(i) / max(violation_ref(i), 1e-6);
                    if reduction_ratio < 0.8
                        augLag.lambda(i) = augLag.lambda(i) + augLag.mu * new_violation(i);
                    end
                else
                    augLag.lambda(i) = max(0, augLag.lambda(i) - augLag.mu * 0.1);
                end
            end
        end

        X = X_new;

        if delta < tp.tol && coll_check.collision_free
            info.converged = true;
            info.collision_free = true;
            fprintf('  -> SCP converged with collision-free trajectory!\n');
            break;
        end
    end

    X_opt = X;
    info.scp_iters = size(info.history, 1);
    info.final_cost = traj_cost(X_opt, cfg);

    d = state_to_data_local(X_opt);
    coll = check_collision_local(d, sys, 0.0);
    info.min_margin = coll.min_margin;
    info.collision_free = coll.collision_free;

    if info.collision_free
        info.success = 1;
        info.converged = 1;
        fprintf('\nTrajOpt SCP SUCCESS: collision_free=%d, margin=%.4f, iters=%d\n', ...
            info.collision_free, info.min_margin, info.scp_iters);
    elseif info.best_collision >= 0.05 && ~isempty(info.best_X)
        X_opt = info.best_X;
        info.min_margin = info.best_collision;
        info.collision_free = true;
        info.success = 1;
        info.converged = 1;
        fprintf('\nTrajOpt SCP: Using best solution with margin=%.4f\n', info.best_collision);
    else
        info.success = 0;
        info.converged = 0;
        fprintf('\nTrajOpt SCP FAILED: Could not find collision-free solution\n');
        fprintf('  best_margin=%.4f, required_margin=0.05\n', info.best_collision);
    end
end

function c = traj_cost(X, cfg)
    tp = cfg.trajopt_params;
    w = tp.state_weights(:);
    N = size(X, 1);
    c = 0;
    for k = 2:(N-1)
        acc = X(k+1,:) - 2*X(k,:) + X(k-1,:);
        c = c + tp.w_smooth * sum((acc(:) .* w).^2);
    end
    for k = 1:(N-1)
        vel = X(k+1,:) - X(k,:);
        c = c + tp.w_vel * sum((vel(:) .* w).^2);
    end
end

function [H, f, Aeq, beq, Aineq, bineq, lb, ub] = trajopt_build_qp_stable(X_ref, cfg, sys, use_collision, trust_scale, penalty_weight)
    N = size(X_ref, 1);
    nx = 9;
    nz = nx * N;
    w = cfg.trajopt_params.state_weights(:);
    ws = cfg.trajopt_params.w_smooth;
    wv = cfg.trajopt_params.w_vel;

    H = zeros(nz, nz);
    f = zeros(nz, 1);

    for k = 2:(N-1)
        for j = 1:nx
            e = zeros(nz, 1);
            base = (k-2)*nx + j;
            e(base)      = 1;
            e(base + nx) = -2;
            e(base+2*nx) = 1;
            H = H + ws * (w(j)^2) * (e * e');
        end
    end

    for k = 1:(N-1)
        for j = 1:nx
            e = zeros(nz, 1);
            base = (k-1)*nx + j;
            e(base)      = -1;
            e(base + nx) = 1;
            H = H + wv * (w(j)^2) * (e * e');
        end
    end

    H = (H + H') / 2 + 1e-8 * eye(nz);

    Aeq = zeros(2*nx, nz);
    beq = zeros(2*nx, 1);
    Aeq(1:nx, 1:nx) = eye(nx);
    beq(1:nx) = cfg.q_start(:);
    Aeq(nx+1:2*nx, (N-1)*nx+1:N*nx) = eye(nx);
    beq(nx+1:2*nx) = cfg.q_goal(:);

    lb = -inf(nz, 1);
    ub = inf(nz, 1);
    jlim = cfg.joint_limits;
    for k = 1:N
        idx = (k-1)*nx + (7:9);
        lb(idx) = jlim(:, 1);
        ub(idx) = jlim(:, 2);
    end

    Aineq = zeros(0, nz);
    bineq = zeros(0, 1);

    if use_collision
        [A_col, b_col] = trajopt_linearize_collision(X_ref, cfg, sys);
        if ~isempty(A_col) && size(A_col, 1) > 0
            Aineq = A_col;
            bineq = b_col;

            violation = max(0, -A_col * X_ref(:) + b_col);
            if sum(violation) > 0 && penalty_weight > 0
                f = f + penalty_weight * (-A_col') * violation;
            end
        end
    end

    trust = 0.5 * trust_scale;
    z_ref = X_ref(:);

    lb(1:nx) = cfg.q_start(:);
    ub(1:nx) = cfg.q_start(:);
    lb((N-1)*nx+1:N*nx) = cfg.q_goal(:);
    ub((N-1)*nx+1:N*nx) = cfg.q_goal(:);

    for k = 2:N-1
        idx = (k-1)*nx + 1:k*nx;
        new_lb = z_ref(idx) - trust;
        new_ub = z_ref(idx) + trust;

        for j = 7:9
            if new_lb(j) > lb(idx(j)), new_lb(j) = lb(idx(j)); end
            if new_ub(j) < ub(idx(j)), new_ub(j) = ub(idx(j)); end
        end

        lb(idx) = max(lb(idx), new_lb);
        ub(idx) = min(ub(idx), new_ub);
    end

    infeasible_idx = find(lb > ub);
    if ~isempty(infeasible_idx)
        for i = infeasible_idx(:)'
            ub(i) = max(ub(i), lb(i) + 1e-6);
        end
    end
end

function sys = build_sys(cfg)
    sys.obs = cfg.obstacles;
    sys.link_lengths = cfg.sys.link_lengths;
    sys.j1_offset = cfg.sys.j1_offset;
    sys.base_dim = cfg.sys.dim_base;
    sys.base_r = cfg.sys.base_r;
end

function d = state_to_data_local(X)
    N = size(X, 1);
    d.pos = X(:, 1:3);
    d.q   = X(:, 7:9);
    d.R   = zeros(3, 3, N);
    for i = 1:N
        d.R(:, :, i) = rpy2rot_local(X(i, 4:6));
    end
end

function coll = check_collision_local(d, sys, d_safe)
    coll.min_margin = Inf;
    coll.violations = 0;
    obs = sys.obs;
    for i = 1:size(d.pos, 1)
        x = [d.pos(i,:), rot2rpy_local(d.R(:,:,i)), d.q(i,:)];
        base_pos = d.pos(i, :);
        ee_pos = calc_ee_pos_local(x, sys);
        check_points = [base_pos; ee_pos];

        for j = 1:size(obs, 1)
            c = obs(j, 1:3);
            r = obs(j, 4) + d_safe;
            for k = 1:size(check_points, 1)
                margin = norm(check_points(k,:) - c) - r;
                coll.min_margin = min(coll.min_margin, margin);
                if margin < 0, coll.violations = coll.violations + 1; end
            end
        end
    end
    coll.collision_free = coll.violations == 0;
end

function ee_pos = calc_ee_pos_local(x, sys)
    pos = x(1:3); Rb = rpy2rot_local(x(4:6)); angles = x(7:9);
    lens = sys.link_lengths; off = sys.j1_offset(:);
    T_base = eye(4); T_base(1:3,1:3)=Rb; T_base(1:3,4)=pos(:);
    T_j1 = T_base*[eye(3),off;0 0 0 1];
    T_j2 = T_j1*rotz_se3(angles(1))*[eye(3),[lens(1);0;0];0 0 0 1];
    T_j3 = T_j2*rotz_se3(angles(2))*[eye(3),[lens(2);0;0];0 0 0 1];
    T_ee = T_j3*rotz_se3(angles(3))*[eye(3),[lens(3);0;0];0 0 0 1];
    ee_pos = T_ee(1:3,4)';
end

function R = rpy2rot_local(rpy)
    Rx = [1 0 0; 0 cos(rpy(1)) -sin(rpy(1)); 0 sin(rpy(1)) cos(rpy(1))];
    Ry = [cos(rpy(2)) 0 sin(rpy(2)); 0 1 0; -sin(rpy(2)) 0 cos(rpy(2))];
    Rz = [cos(rpy(3)) -sin(rpy(3)) 0; sin(rpy(3)) cos(rpy(3)) 0; 0 0 1];
    R = Rz * Ry * Rx;
end

function rpy = rot2rpy_local(R)
    sy = -R(3,1); cy = sqrt(max(0,1-sy^2));
    if cy > 1e-8
        rpy = [atan2(R(3,2),R(3,3)), atan2(sy,cy), atan2(R(2,1),R(1,1))];
    else
        rpy = [atan2(-R(2,3),R(2,2)), sign(sy)*pi/2, 0];
    end
end

function T = rotz_se3(th)
    c = cos(th); s = sin(th);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end