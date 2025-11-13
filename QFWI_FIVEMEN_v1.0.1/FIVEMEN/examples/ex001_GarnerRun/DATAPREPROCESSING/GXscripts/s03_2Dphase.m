clear; clc
addpath('~/001_FIVEMEN/FIVEMEN/FIVEMEN_4DK/5men_mat_tools');

% Follow Forbriger et al., 2014, GJI
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% User parameters
nsrc = 74;      % Number of sources
dir0 = '/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/02_shots/';
dir1 = '/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/03_2Dphase/';
npad = 2000;    % Number of zeros padding before t0 (will be removed later in this script)
bdir = [dir1, 'binary/'];

% nsrc = 1;   % TODO

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Make directories
if ~exist(dir1, 'dir')
    mkdir(dir1)
end
if ~exist(bdir, 'dir')
    mkdir(bdir)
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Go through all the shots
for isrc = 1 : nsrc
    fprintf('Working on src #%.2i\n', isrc);
    
    % Loading data & fetch parameters
    idx = num2str(isrc, '%.2i');
    f0 = [dir0 'shot_' idx '.rsf'];
    nt = rsffetch(f0, 'n1');
    dt = rsffetch(f0, 'd1');
    ot = rsffetch(f0, 'o1');
    nr = rsffetch(f0, 'n2');
    dr = rsffetch(f0, 'd2');
    or = rsffetch(f0, 'o2');
    F_data = rsffetch(f0, 'in', true);
    d0 = rsf2mat(F_data, [nt, nr], '');
    d0 = [zeros(npad, nr); d0];     % Padding zeros
    
    % Set-up the frequency axis and the filter
    f_vec = make_dual_dim(nt + npad, dt);
    w_vec = f_vec * 2 * pi;
    Ff_vec = sqrt(pi ./ w_vec) .* exp(1i * pi / 4);     % Shift filter
    
    % Shift the the frequency domain
    Fd0 = fft(d0, [], 1);
    Fd0_vec = fftshift(Fd0, 1);
    Fd1_vec = Fd0_vec .* (Ff_vec * ones(1, nr));
    Fd1 = ifftshift(Fd1_vec, 1);
    Fd1(1, :) = 0.;
    for i = 1 : nr
        Fd1(:, i) = recons_conj(Fd1(:, i));
    end
    d1 = ifft(Fd1, [], 1);
    d1 = d1(npad + 1 : end, :);
    
    % Write into the rsf file
    f1 = ['shot_' idx];
    par_str = strcat('n1=', num2str(nt), '\nd1=', num2str(dt), '\no1=', num2str(ot), ...
                     '\nlabel1="Time"', '\nunit1="s"', ...
                     '\nn2=', num2str(nr), '\nd2=', num2str(dr), '\no2=', num2str(or), ...
                     '\nlabel2="Trace"', '\nunit2="#"', ...
                     '\ndata_format="native_float"');
    Smen_writersf(par_str, dir1, f1, d1, bdir);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Plot one trace
isrc = 30;
ir = 40;

% Loading data & fetch parameters
idx = num2str(isrc, '%.2i');
f0 = [dir0 'shot_' idx '.rsf'];
f1 = [dir1 'shot_' idx '.rsf'];
nt = rsffetch(f0, 'n1');
dt = rsffetch(f0, 'd1');
ot = rsffetch(f0, 'o1');
nr = rsffetch(f0, 'n2');
dr = rsffetch(f0, 'd2');
or = rsffetch(f0, 'o2');
F_data0 = rsffetch(f0, 'in', true);
F_data1 = rsffetch(f1, 'in', true);

d0 = rsf2mat(F_data0, [nt, nr], '');
d1 = rsf2mat(F_data1, [nt, nr], '');
ta = (0 : (nt - 1))' * dt + ot;
d0 = d0(:, ir); d0 = d0 / max(abs(d0(:)));
d1 = d1(:, ir); d1 = d1 / max(abs(d1(:)));

% Spectrum
Fd0 = fft(d0, [], 1);
Fd1 = fft(d1, [], 1);
f_vec = make_dual_dim(nt, dt);

% Plot 
figure(1); clf;
set(gcf, 'position', [100, 100, 600, 600]);
subplot(211);
plot(ta, d0, 'k', 'linewidth', 2); hold on;
plot(ta, d1, 'r', 'linewidth', 2);
xlabel('Time (s)');
ylabel('Amplitude');
legend('before', 'after');
title(['Source #' num2str(isrc) ' Trace #' num2str(ir)]);
subplot(212);
plot(f_vec, abs(fftshift(Fd0)), 'k', 'linewidth', 2); hold on;
plot(f_vec, abs(fftshift(Fd1)), 'r', 'linewidth', 2);
legend('before', 'after');
xlim([0, 150]);
xlabel('Frequency (Hz)');
ylabel('Magnitude');
