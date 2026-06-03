function vis_gcs_regions(regions, obstacles, start_pos, goal_pos)
%VIS_GCS_REGIONS  可视化GCS凸集分解结果

    figure('Name', 'GCS Convex Sets', 'Color', 'w', 'Position', [100 100 1000 800]);

    subplot(1, 2, 1);
    hold on; grid on; box on;

    colors = lines(length(regions));

    for i = 1:length(regions)
        r = regions(i);
        plot_region_3d(r, colors(i, :), 0.3);
        text(r.center(1), r.center(2), r.center(3), sprintf('%d', i), ...
            'FontSize', 12, 'FontWeight', 'bold');
    end

    n_obs = size(obstacles, 1);
    for i = 1:n_obs
        [X, Y, Z] = sphere(20);
        X = X * obstacles(i, 4) + obstacles(i, 1);
        Y = Y * obstacles(i, 4) + obstacles(i, 2);
        Z = Z * obstacles(i, 4) + obstacles(i, 3);
        surf(X, Y, Z, 'FaceColor', [0.8 0.2 0.2], 'FaceAlpha', 0.6, 'EdgeColor', 'none');
    end

    plot3(start_pos(1), start_pos(2), start_pos(3), 'go', 'MarkerSize', 15, 'MarkerFaceColor', 'g', 'LineWidth', 2);
    plot3(goal_pos(1), goal_pos(2), goal_pos(3), 'r*', 'MarkerSize', 15, 'LineWidth', 2);

    xlabel('X'); ylabel('Y'); zlabel('Z');
    title('GCS Convex Set Decomposition');
    legend('Convex Regions', 'Obstacles', 'Start', 'Goal', 'Location', 'best');
    axis equal; view(3);

    subplot(1, 2, 2);
    hold on; grid on;

    adj = regions.adjacency;
    gplot(adj, reshape([regions.center], 3, length(regions))', 'o-');
    title('Region Connectivity Graph');
    xlabel('X'); ylabel('Y');

    for i = 1:length(regions)
        text(regions(i).center(1), regions(i).center(2), sprintf('%d', i), ...
            'FontSize', 10, 'FontWeight', 'bold');
    end
end

function plot_region_3d(region, color, alpha)
    if isempty(region.vertices) || size(region.vertices, 1) < 4
        plot3(region.center(1), region.center(2), region.center(3), 'o', ...
            'Color', color, 'MarkerSize', 10, 'MarkerFaceColor', color);
        return;
    end

    vertices = region.vertices;
    n_v = size(vertices, 1);

    if n_v >= 4
        center = mean(vertices, 1);

        for i = 1:n_v
            for j = (i+1):n_v
                for k = (j+1):n_v
                    v1 = vertices(i, :);
                    v2 = vertices(j, :);
                    v3 = vertices(k, :);

                    normal = cross(v2 - v1, v3 - v1);
                    if dot(normal, center - v1) > 0
                        normal = -normal;
                    end

                    if all(region.A * ((v1 + v2 + v3)/3)' <= region.b' + 0.1)
                        fill3([v1(1), v2(1), v3(1)], ...
                              [v1(2), v2(2), v3(2)], ...
                              [v1(3), v2(3), v3(3)], ...
                              color, 'FaceAlpha', alpha, 'EdgeColor', 'k');
                    end
                end
            end
        end
    end
end
