function [w] = Smen_estwavelet(u, d, w0, nolist, npad, wl, irmin, dt)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Padding zeros for the data, synthetic, and the original wavelet
% Figure out original parameters
[nt0, nr0] = size(u);

% Remove the not-used traces
u0 = u;
d0 = d;
u = zeros(nt0, nr0 - length(nolist));
d = zeros(nt0, nr0 - length(nolist));
ii = 0;
for ir = 1 : nr0
    if ~ismember(ir, nolist)
        ii = ii + 1;
        u(:, ii) = u0(:, ir);
        d(:, ii) = d0(:, ir);
    end
end
nr = nr0 - length(nolist);

% Padding zeros for the original wavelet (beginning and end)
w0 = [zeros(npad, 1); w0; zeros(nt0 - length(w0), 1)];

% Padding zeros for the data and the synethics (at the beginning)
u = [zeros(npad, nr); u];
d = [zeros(npad, nr); d];
u0 = [zeros(npad, nr0); u0];
d0 = [zeros(npad, nr0); d0];
nt = nt0 + npad;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Compute the shaping ratio in the frequency domain
% FFT and extract the real & imaginary parts
Fw0 = fft(w0);
Fu = fft(u, [], 1);
Fd = fft(d, [], 1);
Fu0 = fft(u0, [], 1);
Fd0 = fft(d0, [], 1);
aa = real(Fd);
bb = imag(Fd);
cc = real(Fu);
dd = imag(Fu);

% Compute the shaping ratio
ratio_num = sum(aa .* cc + bb .* dd, 2) + 1i * sum(aa .* dd - bb .* cc, 2);
ratio_den = sum(cc .^ 2 + dd .^ 2, 2);
Fratio = ratio_num ./ (ratio_den + max(abs(ratio_den(:))) * wl);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Generate the new wavelet
Fw = Fw0 .* conj(Fratio);
Fw = recons_conj(Fw);
w = ifft(Fw);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Scale and shift the wavelet using the trace with the minimum offset

% Shaped synthetic
Fu2 = Fu0 .* (conj(Fratio) * ones(1, nr0));
for ir = 1 : nr0
    Fu2(:, ir) = recons_conj(Fu2(:, ir));
end
u2 = ifft(Fu2, [], 1);

% Extract the minimum-offset trace and solve the least-square scalar (or
% simple maximum normalization)
d0_rmin = d0(:, irmin);
u2_rmin = u2(:, irmin);
w_s = max(d0_rmin(:)) / max(u2_rmin(:));
[r_corr, lag_corr] = xcorr(d0_rmin(:), u2_rmin);
[~, ilag] = max(r_corr(:));
itshift = lag_corr(ilag);

% Shift
u2_rmin3 = [u2_rmin; u2_rmin; u2_rmin];
u2_rmin = u2_rmin3(nt + 1 - itshift : nt * 2 - itshift);
w3 = [w; w; w];
w = w3(nt + 1 - itshift : nt * 2 - itshift) * w_s;
% u2_rmin = [u2_rmin(itshift + 1 : end); u2_rmin(1 : itshift)];
% w = [w(itshift + 1 : end); w(1 : itshift)] * w_s;
% w_s = (u2_rmin' * d0_rmin) / (u2_rmin' * u2_rmin);
% w = w * w_s;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Double check
clf;
ta = (0 : (nt - 1)) * dt;
subplot(321);
plot(ta, w0, 'k', 'linewidth', 2); title('Original wavelet');
subplot(322);
plot(ta, w, 'k', 'linewidth', 2); title('New wavelet');
subplot(323);
plot(ta, u0(:, irmin), 'r', 'linewidth', 2); title(['original synthetic (trace #' num2str(irmin) ')']);
subplot(324);
plot(ta, d0_rmin, 'k', 'linewidth', 2); hold on;
plot(ta, u2_rmin * w_s, 'r', 'linewidth', 2);
% plot(ta, d0(:, irmin), 'k', 'linewidth', 2); hold on;
% plot(ta, u2(:, irmin) * w_s, 'r', 'linewidth', 2);
% legend('Data', 'Shaped synthetic');
title(['Data v.s. Shaped synthetic (trace #' num2str(irmin) ')']);
subplot(3, 2, [5, 6]);
Smen_wiggle2(d0, u2, dt, 0.6);
title('Data v.s. Shaped synthetic (Wiggle plot)');