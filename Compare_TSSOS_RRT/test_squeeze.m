R_base = rand(8, 3, 3);
Ri = R_base(1, :, :);
disp('Before squeeze:'); disp(size(Ri));
Ri_squeezed = squeeze(Ri);
disp('After squeeze:'); disp(size(Ri_squeezed));

% Test rot_mat_to_rpy
sy = sqrt(Ri_squeezed(1,1)^2 + Ri_squeezed(2,1)^2);
disp('sy:'); disp(sy);