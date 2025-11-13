function [x_f, x_hist, d_hist] = GX_mask_PCG(A, b, x0, itermax, tol, M, mask)
% Preconditioned conjugate gradient (PCG) to solve linear problems

x0 = x0 .* mask;    % mask
x = x0;
r = A * x - b;
y = M \ r;
p = -y;
delta1 = r' * y;

n = length(x0);
d_hist = zeros(1, itermax + 1);
x_hist = zeros(n, itermax + 1);
d_hist(:, 1) = delta1;
x_hist(:, 1) = x(:);

for iter = 1 : itermax
    if (delta1 <= tol) break; end
    xi = A * p;
    xi = xi .* mask;    % mask
    alpha = delta1 / (p' * xi);
    x = x + alpha * p;
    r = r + alpha * xi;
    y = M \ r;
    delta0 = delta1;
    delta1 = r' * y;
    beta = delta1 / delta0;
    p = -y + beta * p;
    
    d_hist(1, iter + 1) = delta1;
    x_hist(:, iter + 1) = x;
end

iter_conv = iter;
d_hist = d_hist(:, 1 : (iter_conv));
x_hist = x_hist(:, 1 : (iter_conv));
x_f = x;