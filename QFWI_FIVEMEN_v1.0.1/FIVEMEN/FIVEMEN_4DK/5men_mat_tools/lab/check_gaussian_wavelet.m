clear; clc; clf;

dt = 4e-5;
A = 1e10;
f = 40;
np = 2;

% f = f;
[w] = Smen_gaussian(dt, A, f, np);
nt0 = length(w);
nt = nt0 * 100;
w_old = w;
w = zeros(nt, 1);
w(1 : nt0) = w_old;
% plot(w);

Fw = fft(w);
nt = length(w);
f_vec = make_dual_dim(nt, dt);
A_vec = fftshift(abs(Fw));

% plot(f_vec, A_vec);
Am = max(A_vec(:));

AA = ifftshift(A_vec);
ff = ifftshift(f_vec);

thres = 5e-1;
i = find(AA <= (Am * thres), 1, 'first');
f_thres = ff(i);
% % plot(f_vec, fftshift(abs(Fw)));
plot(f_vec, A_vec, 'k', 'linewidth', 2); hold on;
xlim([-200, 200]);
plot([f_thres, f_thres], [0, Am], 'r--', 'linewidth', 2);

f_thres / f