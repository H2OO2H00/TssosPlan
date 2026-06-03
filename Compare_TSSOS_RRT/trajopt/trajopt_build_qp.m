function [H, f, Aeq, beq, Aineq, bineq, lb, ub] = trajopt_build_qp(X_ref, cfg, sys, use_collision, trust_scale)
%TRAJOPT_BUILD_QP  组装 SCP 子问题 QP (quadprog 标准形式)
%   min 0.5*z'*H*z + f'*z
%   s.t. Aeq*z = beq, Aineq*z >= bineq, lb <= z <= ub

    if nargin < 4, use_collision = true; end
    if nargin < 5, trust_scale = 1.0; end

    N = size(X_ref, 1);
    nx = 9;
    nz = nx * N;
    w = cfg.trajopt_params.state_weights(:);
    ws = cfg.trajopt_params.w_smooth;
    wv = cfg.trajopt_params.w_vel;

    H = zeros(nz, nz);
    f = zeros(nz, 1);

    % 加速度平滑: sum_k ||x_{k+1} - 2x_k + x_{k-1}||_W^2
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

    % 速度正则: sum_k ||x_{k+1} - x_k||_W^2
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

    % 等式: x_1 = q_start, x_N = q_goal
    Aeq = zeros(2*nx, nz);
    beq = zeros(2*nx, 1);
    Aeq(1:nx, 1:nx) = eye(nx);
    beq(1:nx) = cfg.q_start(:);
    Aeq(nx+1:2*nx, (N-1)*nx+1:N*nx) = eye(nx);
    beq(nx+1:2*nx) = cfg.q_goal(:);

    % 关节限位盒约束 (每个路点)
    lb = -inf(nz, 1);
    ub = inf(nz, 1);
    jlim = cfg.joint_limits;
    for k = 1:N
        idx = (k-1)*nx + (7:9);
        lb(idx) = jlim(:, 1);
        ub(idx) = jlim(:, 2);
    end

    % 碰撞线性不等式
    Aineq = zeros(0, nz);
    bineq = zeros(0, 1);
    
    if use_collision
        [A_col, b_col] = trajopt_linearize_collision(X_ref, cfg, sys);
        if ~isempty(A_col) && size(A_col, 1) > 0
            Aineq = A_col;
            bineq = b_col;

            violation = max(0, -A_col * X_ref(:) + b_col);
            if sum(violation) > 0
                penalty_weight = 500.0;
                f = f + penalty_weight * (-A_col') * violation;
            end
        end
    end

    % 信赖域: 限制每步偏离参考 (帮助 SCP 稳定)
    trust = 0.5 * trust_scale;
    z_ref = X_ref(:);
    lb = max(lb, z_ref - trust);
    ub = min(ub, z_ref + trust);
    lb(1:nx) = cfg.q_start(:);
    ub(1:nx) = cfg.q_start(:);
    lb((N-1)*nx+1:N*nx) = cfg.q_goal(:);
    ub((N-1)*nx+1:N*nx) = cfg.q_goal(:);
end
