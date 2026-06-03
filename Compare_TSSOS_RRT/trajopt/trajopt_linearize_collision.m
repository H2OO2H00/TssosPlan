function [A_ineq, b_ineq] = trajopt_linearize_collision(X_ref, cfg, sys)
%TRAJOPT_LINEARIZE_COLLISION  线性化球形避障: 只检查基座和末端执行器

    N = size(X_ref, 1);
    obs = cfg.obstacles;
    d_safe = cfg.trajopt_params.d_safe;
    eps_fd = cfg.trajopt_params.fd_eps;
    n_obs = size(obs, 1);
    n_pts = 2;  % 只检查基座和末端

    ncon = N * n_pts * n_obs;
    A_ineq = zeros(ncon, 9 * N);
    b_ineq = zeros(ncon, 1);
    row = 0;

    for k = 1:N
        x_ref = X_ref(k, :);
        pts_ref = fk_check_points_base_ee(x_ref, sys);

        for ip = 1:n_pts
            p_ref = pts_ref(ip, :);
            grad_p = numeric_jacobian_point(x_ref, ip, sys, eps_fd);

            for io = 1:n_obs
                row = row + 1;
                c = obs(io, 1:3);
                r_safe = obs(io, 4) + d_safe;

                diff = p_ref - c;
                dist = norm(diff);
                if dist < 1e-6
                    n_vec = [1, 0, 0];
                else
                    n_vec = diff / dist;
                end

                J_row = n_vec * grad_p;
                g_ref = n_vec * (p_ref(:) - c(:)) - r_safe;
                b_k = -g_ref + J_row * x_ref(:);

                idx = (k - 1) * 9 + (1:9);
                A_ineq(row, idx) = J_row;
                b_ineq(row) = b_k;
            end
        end
    end
end

function grad_p = numeric_jacobian_point(x, pt_idx, sys, eps_fd)
    grad_p = zeros(3, 9);
    for j = 1:9
        xp = x; xp(j) = xp(j) + eps_fd;
        xm = x; xm(j) = xm(j) - eps_fd;
        pp = fk_check_points_base_ee(xp, sys);
        pm = fk_check_points_base_ee(xm, sys);
        grad_p(:, j) = (pp(pt_idx, :)' - pm(pt_idx, :)') / (2 * eps_fd);
    end
end

function pts = fk_check_points_base_ee(x, sys)
    % 只返回基座和末端执行器位置
    pos = x(1:3);
    Rb  = rpy2rot_local(x(4:6));
    angles = x(7:9);
    lens = sys.link_lengths;
    off  = sys.j1_offset(:);

    T_base = eye(4);
    T_base(1:3, 1:3) = Rb;
    T_base(1:3, 4)   = pos(:);

    % 计算末端执行器位置
    T_j1 = T_base * [eye(3), off; 0 0 0 1];
    T_j2 = T_j1 * rotz_se3(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
    T_j3 = T_j2 * rotz_se3(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
    T_ee = T_j3 * rotz_se3(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];

    % 只返回基座和末端
    pts = [
        pos(:)';           % 基座中心 (pt_idx = 1)
        T_ee(1:3, 4)'      % 末端执行器 (pt_idx = 2)
    ];
end

function R = rpy2rot_local(rpy)
    Rx = [1 0 0; 0 cos(rpy(1)) -sin(rpy(1)); 0 sin(rpy(1)) cos(rpy(1))];
    Ry = [cos(rpy(2)) 0 sin(rpy(2)); 0 1 0; -sin(rpy(2)) 0 cos(rpy(2))];
    Rz = [cos(rpy(3)) -sin(rpy(3)) 0; sin(rpy(3)) cos(rpy(3)) 0; 0 0 1];
    R = Rz * Ry * Rx;
end

function T = rotz_se3(th)
    c = cos(th); s = sin(th);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end
