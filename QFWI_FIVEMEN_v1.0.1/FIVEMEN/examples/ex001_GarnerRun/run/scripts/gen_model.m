%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  gen_model.m: Generate initial and target models (velocity, density and Q),
%  source-receiver geometry, and source time function
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/13/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;clc
addpath('../../../../FIVENMEN_4DK/5men_mat_tools');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid Geometry
nx = 101;
nz = 151;
dx = .8;
dz = .8;
ox = 0.;
oz = 0.;

x = (0 : (nx-1)) * dx + ox;
z = (0 : (nz-1)) * dz + oz;
[xg, zg] = meshgrid(x, z);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Models (velocity, density and Q)
% Velocity
c0  = ones(nz, nx) * 3000;

xc = (40 - 1) * dx;
zc = (51 - 1) * dz;
r = 10 * dx;
ca = 3050;
d = sqrt((xg - xc).^2 + (zg - zc).^2);
c0t = c0;
for ix = 1 : nx
    for iz = 1 : nz
        if d(iz, ix) < r
            c0t(iz, ix) = ca;
        end
    end
end

% Attenuation
Q = ones(nz, nx) * 100;

xc = (66 - 1) * dx;
zc = (91 - 1) * dx;
r = 10 * dx;
Qa = 50;
d = sqrt((xg - xc).^2 + (zg - zc).^2);
Qt = Q;
for ix = 1 : nx
    for iz = 1 : nz
        if d(iz, ix) < r
            Qt(iz, ix) = Qa;
        end
    end
end

% Density
rho = ones(nz, nx) * 2200;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Source
nsrc = 1;
izsrc = linspace(1, nz, (nsrc + 2));
izsrc = round(izsrc(2 : (end - 1)));
zsrc = z(izsrc);
xsrc = ones(size(zsrc)) * 1 * dx;

% Assemble sources
src = [xsrc(:) zsrc(:)]';
src_par_str = strcat('n1=2', '\nn2=', num2str(nsrc), ...
                     '\nd2=1', '\no2=0', ...
                     '\nlabel1="Coordinate(x-z)"', '\nlabel2="Source"', ...
                     '\ndata_format="native_float"');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Receiver locations (fixed spread)
nrec = 51;
rec = zeros(2, nrec, nsrc);
for isrc = 1 : nsrc
    izrec = linspace(1, nz, nrec);
    zrec = oz + (izrec - 1) * dz;
    xrec = ones(size(zrec)) * (nx - 2) * dx;
    rec(1, :, isrc) = xrec(:)';
    rec(2, :, isrc) = zrec(:)';
end

% Assemble receivers
rec_par_str = strcat('n1=2', '\nn2=', num2str(nrec), '\nn3=', num2str(nsrc), ...
                     '\nd2=1', '\nd3=1', '\no2=0', '\no3=0', ...
                     '\nlabel1="Coordinate(x-z)"', '\nlabel2="Receiver"', '\nlabel3="Source"', ...
                     '\ndata_format="native_float"');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Source time function
dt = 1e-4;       % Time interval
A = 1e5;         % Amplitude
fricker = 150;    % Ricker wavelet peak frequency
w_stf = Smen_ricker(dt, A, fricker, 3);
nt_stf = length(w_stf);

% Assemble source time function
stf = w_stf(:) * ones(1, nsrc);
stf_par_str = strcat('n1=', num2str(nt_stf), '\nn2=', num2str(nsrc), ...
                     '\nd1=', num2str(dt), '\nd2=1', ...
                     '\no1=0', '\no2=0', ...
                     '\nunit1="s"', ...
                     '\nlabel1="Time"', '\nlabel2="Source"', ...
                     '\ndata_format="native_float"');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot
isrc = 1;   % Pick a random source to plot

figure(1);
subplot(311);
imagesc([x(1), x(end)], [z(1), z(end)], c0t); colorbar; hold on;
plot(xsrc, zsrc, 'w*', 'MarkerSize', 6);
title('Target c0', 'FontSize', 14);

figure(1);
subplot(312);
imagesc([x(1), x(end)], [z(1), z(end)], c0); colorbar; hold on;
plot(xsrc, zsrc, 'w*', 'MarkerSize', 6);
plot(rec(1, :, isrc), rec(2, :, isrc), 'wv', 'Markersize', 6);
title('Initial c0', 'FontSize', 14);

figure(1);
subplot(313);
imagesc([x(1), x(end)], [z(1), z(end)], 1 ./ Qt); colorbar; hold on;
title('Target 1/Q', 'FontSize', 14);

figure(2);
x_plot = 600;
ix_plot = round((x_plot - ox) / dx) + 1;
plot(z, c0t(:, ix_plot), 'k', 'linewidth', 2); hold on;
plot(z, c0(:, ix_plot), 'r--', 'linewidth', 2);

figure(2);
plot(((1 : nt_stf) - 1) * dt, w_stf, 'k', 'linewidth', 2);
title('Source wavelet', 'Fontsize', 14);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Output RSF and BIN files
o1 = oz;
o2 = ox;
n1 = nz;
n2 = nx;
d1 = dz;
d2 = dx;
data_format = 'native_float';
label1 = 'z';
label2 = 'x';
unit1 = 'm';
unit2 = 'm';

par_str = strcat( 'n1=', num2str(n1), '\nn2=', num2str(n2), ...
                 '\no1=', num2str(o1), '\no2=', num2str(o2), ...
                 '\nd1=', num2str(d1), '\nd2=', num2str(d2), ...
                 '\ndata_format="', data_format, '"', ...
                 '\nlabel1="', label1, '"', '\nlabel2="', label2, '"', ...
                 '\nunit1="', unit1, '"', '\nunit2="', unit2, '"');

             
dir = '../model/';    % relative path
if ~exist(dir, 'dir')
    mkdir(dir);
end

Smen_writersf(par_str, dir, 'm_c0',  c0);
Smen_writersf(par_str, dir, 'm_c0t', c0t);
Smen_writersf(par_str, dir, 'm_Q',   Q);
Smen_writersf(par_str, dir, 'm_Qt',  Qt);
Smen_writersf(par_str, dir, 'm_rho', rho);
Smen_writersf(src_par_str, dir, 'src', src);
Smen_writersf(rec_par_str, dir, 'rec', rec);
Smen_writersf(stf_par_str, dir, 'stf', stf);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Save mat file
ppdir = '../../post_proc/results';
if ~exist(ppdir, 'dir')
    mkdir(ppdir);
end
matfile = [ppdir '/models.mat'];
save(matfile, 'c0', 'c0t', 'Q', 'Qt', 'rho', 'src', 'rec', 'stf',...
    'dt', 'nx', 'nz', 'dx', 'dz', 'ox', 'oz', 'nsrc', 'nrec', 'nt_stf');
