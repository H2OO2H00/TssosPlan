f_tssos = 'results/tssos_result.mat';
data = matfile(f_tssos);
p_base = data.p_base;
q_joints = data.q_joints;
R_base = data.R_base;

Time = size(p_base, 1);
disp(['Time = ', num2str(Time)]);
disp(['R_base size = ', num2str(size(R_base))]);

identity_R = eye(3);
for i = 1:Time
    Ri = R_base(i, :, :);
    disp(['i=', num2str(i), ', Ri size before squeeze = ', num2str(size(Ri))]);
    Ri = squeeze(Ri);
    disp(['i=', num2str(i), ', Ri size after squeeze = ', num2str(size(Ri))]);
    
    if any(isnan(Ri(:))) || any(isinf(Ri(:)))
        Ri = identity_R;
    end
    if det(Ri) < 0.5
        Ri = identity_R;
    end
    
    sy = sqrt(Ri(1,1)^2 + Ri(2,1)^2);
    disp(['sy = ', num2str(sy)]);
end