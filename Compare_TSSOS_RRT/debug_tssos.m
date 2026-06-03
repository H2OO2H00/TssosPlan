f_tssos = 'results/tssos_result.mat';
data = matfile(f_tssos);
vars = who(data);
disp('Variables in TSSOS file:');
disp(vars);

if ismember('p_base', vars)
    p_base = data.p_base;
    disp('p_base size:'); disp(size(p_base));
end

if ismember('q_joints', vars)
    q_joints = data.q_joints;
    disp('q_joints size:'); disp(size(q_joints));
end

if ismember('R_base', vars)
    R_base = data.R_base;
    disp('R_base size:'); disp(size(R_base));
    disp('R_base sample (first row):');
    disp(R_base(1,:,:));
end