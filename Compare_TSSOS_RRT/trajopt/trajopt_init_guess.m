function X0 = trajopt_init_guess(cfg, mode)
%TRAJOPT_INIT_GUESS  生成 TrajOpt 初始轨迹 (N x 9)
%   X0 = trajopt_init_guess(cfg, 'linear')
%   X0 = trajopt_init_guess(cfg, 'rrt')

    if nargin < 2 || isempty(mode)
        mode = cfg.trajopt_params.init_mode;
    end

    N = cfg.trajopt_params.num_waypoints;
    q_start = cfg.q_start;
    q_goal  = cfg.q_goal;

    switch lower(mode)
        case 'linear'
            X0 = interp_states(q_start, q_goal, N);

        case 'rrt'
            rrt_file = fullfile(cfg.result_dir, 'rrt_result.mat');
            if ~isfile(rrt_file)
                error('RRT 结果不存在: %s。请先运行 run_rrt.m', rrt_file);
            end
            raw = load(rrt_file);
            if isfield(raw, 'rrt_path') && ~isempty(raw.rrt_path)
                path = raw.rrt_path;
            else
                error('rrt_result.mat 中无有效 rrt_path');
            end
            t_old = linspace(0, 1, size(path, 1));
            t_new = linspace(0, 1, N);
            X0 = zeros(N, 9);
            for k = 1:3
                X0(:, k) = interp1(t_old, path(:, k), t_new)';
            end
            for k = 4:6
                rpy_old = path(:, k);
                rpy_new = zeros(N, 1);
                for i = 1:N
                    ti = t_new(i);
                    idx = ti * (size(path,1) - 1) + 1;
                    i0 = floor(idx);
                    i1 = min(i0 + 1, size(path, 1));
                    frac = idx - i0;
                    d = angdiff_vec(path(i1, k) - path(i0, k));
                    rpy_new(i) = path(i0, k) + frac * d;
                end
                X0(:, k) = rpy_new;
            end
            for k = 7:9
                X0(:, k) = interp1(t_old, path(:, k), t_new)';
            end
            X0(1, :)   = q_start;
            X0(end, :) = q_goal;

        otherwise
            error('未知 init_mode: %s (支持 linear / rrt)', mode);
    end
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

function v = angdiff_vec(v)
    v = mod(v + pi, 2*pi) - pi;
end
