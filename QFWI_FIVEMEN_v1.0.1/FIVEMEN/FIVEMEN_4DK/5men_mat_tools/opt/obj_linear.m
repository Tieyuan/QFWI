function [J_hist] = obj_linear(A, b, x_hist)
% Compute objective function history for linear problems

niter = size(x_hist, 2);
J_hist = zeros(niter, 1);

for i = 1 : niter
    x = x_hist(:, i);
    J_hist(i) = x' * A * x / 2 - b' * x;
end