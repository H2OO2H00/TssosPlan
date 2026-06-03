function utils = robot_fk_utils()
%ROBOT_FK_UTILS  返回共享 FK/运动学工具函数句柄集合（便于 trajopt 调用）
    utils.state_dim = 9;
    utils.fk_check_points = @fk_check_points;
    utils.fk_ee = @fk_ee;
    utils.state_to_data = @state_to_data;
    utils.data_to_states = @data_to_states;
    utils.calc_fk_batch = @calc_fk_batch;
    utils.check_path_collision = @check_path_collision;
    utils.calc_metrics = @calc_metrics;
    utils.resample_trajectory = @resample_trajectory;
    utils.rpy2rot = @rpy2rot_matlab;
    utils.get_rotation_at = @get_rotation_at;
    utils.angdiff = @angdiff_vec;
    utils.interp_states = @interp_states;
    utils.get_box_vertices = @get_box_vertices;
end

%% ========== 状态 <-> 轨迹数据 ==========
function d = state_to_data(X)
    N = size(X, 1);
    d.pos = X(:, 1:3);
    d.rpy = X(:, 4:6);
    d.q   = X(:, 7:9);
    d.R   = zeros(3, 3, N);
    for i = 1:N
        d.R(:, :, i) = rpy2rot_matlab(X(i, 4:6));
    end
end

function X = data_to_states(d)
    N = size(d.pos, 1);
  if isfield(d, 'rpy')
        rpy = d.rpy;
    else
        rpy = zeros(N, 3);
        for i = 1:N
            rpy(i, :) = rot2rpy(get_rotation_at(d.R, i));
        end
    end
    X = [d.pos, rpy, d.q];
end

function X = interp_states(q_start, q_goal, N)
    X = zeros(N, 9);
    t = linspace(0, 1, N)';
    for k = 1:3
        X(:, k) = q_start(k) + t * (q_goal(k) - q_start(k));
    end
    for k = 4:6
        delta = angdiff_vec(q_goal(k) - q_start(k));
        X(:, k) = q_start(k) + t * delta;
    end
    for k = 7:9
        X(:, k) = q_start(k) + t * (q_goal(k) - q_start(k));
    end
end

%% ========== 正运动学 ==========
function pts = fk_check_points(x, sys)
    pos = x(1:3);
    Rb  = rpy2rot_matlab(x(4:6));
    angles = x(7:9);
    lens = sys.link_lengths;
    off  = sys.j1_offset(:);

    T_base = eye(4);
    T_base(1:3, 1:3) = Rb;
    T_base(1:3, 4)   = pos(:);

    T_j1 = T_base * [eye(3), off; 0 0 0 1];
    T_j2 = T_j1 * rotz_se3(angles(1)) * [eye(3), [lens(1); 0; 0]; 0 0 0 1];
    T_j3 = T_j2 * rotz_se3(angles(2)) * [eye(3), [lens(2); 0; 0]; 0 0 0 1];
    T_ee = T_j3 * rotz_se3(angles(3)) * [eye(3), [lens(3); 0; 0]; 0 0 0 1];

    pts = [
        pos(:)';
        T_j1(1:3, 4)';
        T_j2(1:3, 4)';
        T_j3(1:3, 4)';
        T_ee(1:3, 4)';
    ];
end

function p_ee = fk_ee(x, sys)
    pts = fk_check_points(x, sys);
    p_ee = pts(end, :);
end

function ee = calc_fk_batch(data, sys)
    N = size(data.pos, 1);
    ee = zeros(N, 3);
    l = sys.link_lengths;
    off = sys.j1_offset(:);
    for i = 1:N
        T = eye(4);
        T(1:3, 1:3) = get_rotation_at(data.R, i);
        T(1:3, 4)   = data.pos(i, :)';
        T = T * [eye(3), off; 0 0 0 1];
        q = data.q(i, :);
        % 使用与 plan.jl 一致的纯Z轴旋转
        T = T * rotz_se3(q(1)) * [eye(3), [l(1); 0; 0]; 0 0 0 1];
        T = T * rotz_se3(q(2)) * [eye(3), [l(2); 0; 0]; 0 0 0 1];
        T = T * rotz_se3(q(3)) * [eye(3), [l(3); 0; 0]; 0 0 0 1];
        ee(i, :) = T(1:3, 4)';
    end
end

%% ========== 碰撞 / 指标 ==========
function coll = check_path_collision(d, sys, d_safe)
    if nargin < 3, d_safe = 0.05; end
    N = size(d.pos, 1);
    coll.min_margin = Inf;
    coll.violations = 0;
    obs = sys.obs;
    for i = 1:N
        x = [d.pos(i,:), rot2rpy(get_rotation_at(d.R, i)), d.q(i,:)];
        pts = fk_check_points(x, sys);
        for j = 1:size(obs, 1)
            c = obs(j, 1:3);
            r = obs(j, 4) + d_safe;
            for k = 1:size(pts, 1)
                margin = norm(pts(k,:) - c) - r;
                coll.min_margin = min(coll.min_margin, margin);
                if margin < 0
                    coll.violations = coll.violations + 1;
                end
            end
        end
    end
    coll.collision_free = coll.violations == 0;
end

function m = calc_metrics(d, ee)
    m.len_base = sum(sqrt(sum(diff(d.pos).^2, 2)));
    m.len_ee   = sum(sqrt(sum(diff(ee).^2, 2)));
    acc_q = diff(d.q, 2);
    if isempty(acc_q)
        m.smooth_q = NaN;
    else
        m.smooth_q = mean(sum(acc_q.^2, 2));
    end
end

function d_new = resample_trajectory(d, num)
    N = size(d.pos, 1);
    if N < 2 || N == num
        d_new = d;
        return;
    end
    t_old = 1:N;
    t_new = linspace(1, N, num);
    d_new.pos = interp1(t_old, d.pos, t_new);
    d_new.q   = interp1(t_old, d.q,   t_new);
    rpy = zeros(N, 3);
    for i = 1:N
        rpy(i, :) = rot2rpy(get_rotation_at(d.R, i));
    end
    rpy_new = interp1(t_old, rpy, t_new);
    d_new.R = eul2rotm_batch(rpy_new);
end

%% ========== 旋转 / 几何辅助 ==========
function v = angdiff_vec(v)
    v = mod(v + pi, 2*pi) - pi;
end

function R = get_rotation_at(Rstack, idx)
    sz = size(Rstack);
    if numel(sz) == 2
        R = Rstack;
    elseif sz(1) == 3 && sz(2) == 3
        R = Rstack(:, :, idx);
    elseif sz(2) == 3 && sz(3) == 3
        R = reshape(Rstack(idx, :, :), 3, 3);
    else
        R = eye(3);
    end
end

function R = rpy2rot_matlab(rpy)
    Rx = [1 0 0; 0 cos(rpy(1)) -sin(rpy(1)); 0 sin(rpy(1)) cos(rpy(1))];
    Ry = [cos(rpy(2)) 0 sin(rpy(2)); 0 1 0; -sin(rpy(2)) 0 cos(rpy(2))];
    Rz = [cos(rpy(3)) -sin(rpy(3)) 0; sin(rpy(3)) cos(rpy(3)) 0; 0 0 1];
    R = Rz * Ry * Rx;
end

function rpy = rot2rpy(R)
    sy = -R(3, 1);
    cy = sqrt(max(0, 1 - sy^2));
    if cy > 1e-8
        roll  = atan2(R(3, 2), R(3, 3));
        pitch = atan2(sy, cy);
        yaw   = atan2(R(2, 1), R(1, 1));
    else
        roll  = atan2(-R(2, 3), R(2, 2));
        pitch = atan2(sy, cy);
        yaw   = 0;
    end
    rpy = [roll, pitch, yaw];
end

function R = eul2rotm_batch(rpy)
    N = size(rpy, 1);
    R = zeros(3, 3, N);
    for i = 1:N
        R(:, :, i) = rpy2rot_matlab(rpy(i, :));
    end
end

function verts = get_box_vertices(center, R, dims)
    dx = dims(1)/2; dy = dims(2)/2; dz = dims(3)/2;
    local = [-dx -dy -dz; dx -dy -dz; dx dy -dz; -dx dy -dz; ...
             -dx -dy  dz; dx -dy  dz; dx dy  dz; -dx dy  dz]';
    verts = (center(:) + R * local)';
end

function T = rotz_se3(th)
    c = cos(th); s = sin(th);
    T = [c -s 0 0; s c 0 0; 0 0 1 0; 0 0 0 1];
end
