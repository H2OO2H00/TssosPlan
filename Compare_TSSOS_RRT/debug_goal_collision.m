function debug_goal_collision()
    cfg = config_shared();
    q = cfg.q_goal;
    obs = cfg.obstacles;
    dim_base = cfg.sys.dim_base;
    lens = cfg.sys.link_lengths;

    pos = q(1:3); rot = q(4:6); angles = q(7:9);
    R_base = eul2rotm_local(rot);
    T_base = eye(4); T_base(1:3,1:3) = R_base; T_base(1:3,4) = pos';
    p_j1_local = [dim_base(1)/2; 0; 0];
    p_j1 = (T_base * [p_j1_local; 1])'; p_j1 = p_j1(1:3);
    vec1 = (R_base * eul2rotm_local([0,0,angles(1)]) * [lens(1);0;0])';
    p_j2 = p_j1 + vec1;
    R_2 = R_base * eul2rotm_local([0,0,angles(1)]) * eul2rotm_local([0,angles(2),0]);
    vec2 = (R_2 * [lens(2);0;0])';
    p_j3 = p_j2 + vec2;
    R_3 = R_2 * eul2rotm_local([0,angles(3),0]);
    vec3 = (R_3 * [lens(3);0;0])';
    p_ee = p_j3 + vec3;
    joints = [p_j1; p_j2; p_j3; p_ee];

    base_verts = get_box_verts(pos, R_base, dim_base);
    points = [pos; joints];

    fprintf('Goal collision debug:\n');
    for k = 1:size(obs, 1)
        c = obs(k, 1:3);
        r = obs(k, 4) + 0.05;
        fprintf('--- obs%d center=[%.2f %.2f %.2f] r=%.2f ---\n', k, c, obs(k,4));
        d0 = norm(pos - c) - r;
        fprintf('  base center margin=%.4f\n', d0);
        for i = 1:8
            d = norm(base_verts(i,:) - c) - r;
            if d <= 0.01
                fprintf('    corner %d margin=%.4f\n', i, d);
            end
        end
        for i = 1:size(points,1)-1
            p1 = points(i,:); p2 = points(i+1,:);
            vec = p2 - p1; len = norm(vec);
            samples = max(1, ceil(len / 0.1));
            for j = 0:samples
                pt = p1 + vec * (j/samples);
                d = norm(pt - c) - r;
                if d <= 0.01
                    fprintf('    link%d sample%d margin=%.4f pt=[%.3f %.3f %.3f]\n', i, j, d, pt);
                end
            end
        end
    end
end

function R = eul2rotm_local(rpy)
    cx = cos(rpy(1)); sx = sin(rpy(1));
    cy = cos(rpy(2)); sy = sin(rpy(2));
    cz = cos(rpy(3)); sz = sin(rpy(3));
    Rx = [1 0 0; 0 cx -sx; 0 sx cx];
    Ry = [cy 0 sy; 0 1 0; -sy 0 cy];
    Rz = [cz -sz 0; sz cz 0; 0 0 1];
    R = Rz * Ry * Rx;
end

function verts = get_box_verts(center, R, dims)
    dx = dims(1)/2; dy = dims(2)/2; dz = dims(3)/2;
    local = [-dx,-dy,-dz; dx,-dy,-dz; dx,dy,-dz; -dx,dy,-dz; ...
             -dx,-dy,dz; dx,-dy,dz; dx,dy,dz; -dx,dy,dz]';
    verts = (center(:) + R * local)';
end
