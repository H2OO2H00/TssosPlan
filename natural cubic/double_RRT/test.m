% 实例化规划器
robot = SpaceRobotPlanner3D_limit();

% 运行路径规划
success = robot.plan();

if success
    robot.exportData('rrt_result.mat'); % 导出数据
    robot.animate();
end
% 如果成功，播放动画
if success
    robot.animate();
end