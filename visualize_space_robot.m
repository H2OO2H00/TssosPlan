function visualize_space_robot(filename)
    % visualize_space_robot
    % 可视化 Julia 生成的空间机械臂轨迹 (支持基座旋转版)
    
    if nargin < 1
        filename = 'log_sanity_3_15.mat'; 
    end
    
    if ~isfile(filename)
        error('File %s not found!', filename);
    end
    
    % 1. 加载数据
    data = load(filename);
    
    % --- 数据提取 ---
    if isfield(data, 'p_base'), p_base = data.p_base;
    elseif isfield(data, 'p_traj_real'), p_base = data.p_traj_real;
    else, error('Missing p_base data'); end
    
    if isfield(data, 'q_joints'), q_joints = data.q_joints;
    elseif isfield(data, 'q_traj'), q_joints = data.q_traj;
    else, error('Missing q_joints data'); end

    % [关键修改] 读取基座旋转矩阵
    % Julia 导出的是 3D 数组 [Time x 3 x 3] 或 [3 x 3 x Time]
    % MATLAB load 后维度可能会变，需要做一下健壮性处理
    if isfield(data, 'R_base')
        R_data = data.R_base;
        % 检查维度，确保是 [Time, 3, 3] 或者调整为 [3, 3, Time]
        dims = size(R_data);
        if dims(1) == size(p_base, 1) && dims(2)==3 && dims(3)==3
            % 格式是 [Time, 3, 3]，我们需要它方便切片
            R_traj = R_data; 
        elseif dims(1)==3 && dims(2)==3
            % 格式是 [3, 3, Time]，转置一下方便后续处理
            R_traj = permute(R_data, [3, 1, 2]);
        else
            warning('R_base dimensions unexpected. Using Identity.');
            R_traj = repmat(eye(3), size(p_base,1), 1, 1);
        end
    else
        warning('R_base not found in .mat file. Using Identity (No Rotation).');
        R_traj = repmat(eye(3), size(p_base,1), 1, 1);
    end
    
    if isfield(data, 'S'), S = data.S; else, S = 0.1; end
    if isfield(data, 'obstacles'), obs = data.obstacles; else, obs = []; end
    
    % 2. 系统参数
    sys.base_dim = [0.5, 0.4, 0.3];
    sys.link_lens = [0.5, 0.5, 0.5]; 
    sys.j1_offset = [0.25, 0.0, 0.0]; 
    
    % 3. 绘图初始化
    figure('Name', 'Space Robot Visualization', 'Color', 'w', 'Position', [100 100 1200 800]);
    hold on; grid on; axis equal; view(3);
    xlabel('X'); ylabel('Y'); zlabel('Z');
    light('Position', [5 5 10], 'Style', 'local'); lighting gouraud;
    
    % 视角
    all_pos = [p_base; [2.0 0 0]];
    margin = 1.0;
    xlim([min(all_pos(:,1))-margin, max(all_pos(:,1))+margin]);
    ylim([min(all_pos(:,2))-margin, max(all_pos(:,2))+margin]);
    zlim([min(all_pos(:,3))-margin, max(all_pos(:,3))+margin]);
    
    % 障碍物 (硬编码+尝试读取)
    obs_c = [1.0, 0.0, 0.0]; obs_r = 0.3;
    if ~isempty(obs)
        try
            if isstruct(obs), c = obs.center ./ S; r = obs.radius / S;
            elseif iscell(obs), c = obs{1} ./ S; r = obs{2} / S;
            else, c = obs_c; r = obs_r; end
            obs_c = c; obs_r = r;
        catch, end
    end
    [x_s,y_s,z_s] = sphere(30);
    surf(x_s*obs_r+obs_c(1), y_s*obs_r+obs_c(2), z_s*obs_r+obs_c(3), ...
         'FaceColor', 'r', 'FaceAlpha', 0.3, 'EdgeColor', 'none');
     
    % 4. 动画对象
    h_base = patch('Vertices', [], 'Faces', [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8], ...
                   'FaceColor', [0.2 0.4 0.8], 'FaceAlpha', 0.8);
    h_links = plot3([],[],[], 'Color', [0.4 0.4 0.4], 'LineWidth', 5);
    
    % 坐标系
    num_frames = 5; 
    h_frames = gobjects(1,num_frames);
    for i=1:num_frames, h_frames(i) = hgtransform; 
        plot3(h_frames(i), [0 .2], [0 0], [0 0], 'r', 'LineWidth', 2);
        plot3(h_frames(i), [0 0], [0 .2], [0 0], 'g', 'LineWidth', 2);
        plot3(h_frames(i), [0 0], [0 0], [0 .2], 'b', 'LineWidth', 2);
    end
    
    title_str = title('Time: 0');
    
    % 5. 动画循环
    T = size(p_base, 1);
    for t = 1:T
        pos = p_base(t,:);
        q = q_joints(t,:);
        
        % [关键修改] 使用读取到的旋转矩阵
        % squeeze 将 (1, 3, 3) 压缩成 (3, 3)
        R_b = squeeze(R_traj(t, :, :)); 
        
        % 简单的正交化校正 (防止可视化爆炸)
        [U,~,V] = svd(R_b);
        R_b = U*V'; 
        
        % 计算运动学
        frames = get_robot_frames(pos, R_b, q, sys);
        
        % 更新图形
        set(h_base, 'Vertices', get_box_vertices(pos, R_b, sys.base_dim));
        pts = cat(1, frames.t);
        set(h_links, 'XData', pts(:,1), 'YData', pts(:,2), 'ZData', pts(:,3));
        
        for i=1:num_frames
            set(h_frames(i), 'Matrix', frames(i).T);
        end
        
        set(title_str, 'String', sprintf('Time: %d', t));
        drawnow; pause(0.05);
    end
end

% ... (get_robot_frames 和 get_box_vertices 函数与之前相同，必须包含在文件末尾)
function frames = get_robot_frames(base_pos, base_R, q, sys)
    rotz = @(th) [cos(th) -sin(th) 0 0; sin(th) cos(th) 0 0; 0 0 1 0; 0 0 0 1];
    roty = @(th) [cos(th) 0 sin(th) 0; 0 1 0 0; -sin(th) 0 cos(th) 0; 0 0 0 1];
    trans = @(p) [eye(3) p(:); 0 0 0 1];
    
    T_base = eye(4); T_base(1:3,1:3) = base_R; T_base(1:3,4) = base_pos';
    T_j1 = T_base * trans(sys.j1_offset) * rotz(q(1));
    T_j2 = T_j1 * trans([sys.link_lens(1);0;0]) * roty(q(2));
    T_j3 = T_j2 * trans([sys.link_lens(2);0;0]) * roty(q(3));
    T_ee = T_j3 * trans([sys.link_lens(3);0;0]);
    
    frames(1).T = T_base; frames(1).t = T_base(1:3,4)';
    frames(2).T = T_j1;   frames(2).t = T_j1(1:3,4)';
    frames(3).T = T_j2;   frames(3).t = T_j2(1:3,4)';
    frames(4).T = T_j3;   frames(4).t = T_j3(1:3,4)';
    frames(5).T = T_ee;   frames(5).t = T_ee(1:3,4)';
end

function verts = get_box_vertices(center, R, dims)
    dx = dims(1)/2; dy = dims(2)/2; dz = dims(3)/2;
    local_verts = [-dx -dy -dz; dx -dy -dz; dx dy -dz; -dx dy -dz;
                   -dx -dy dz; dx -dy dz; dx dy dz; -dx dy dz]';
    verts = (center(:) + R * local_verts)';
end