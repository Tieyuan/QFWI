%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  genPC2.m: Generate multiparameter preconditioner (Pcc-Pcg-Pgc-Pgg)
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/13/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;clc
addpath('../../../../FIVEMEN_4DK/5men_mat_tools');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load geometry files
rdir = '../results/';
modelfile = [rdir, 'models.mat'];
load(modelfile);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Generate Preconditioner
PC = zeros(nz, nx, 4);

% z-power for velocity and attenuation
z = ((1 : nz) - 1) * dz;
Pcc = z(:) * ones(1, nx);
Pcg = zeros(nz, nx);
Pgc = zeros(nz, nx);
Pgg = z(:) * ones(1, nx);

PC(:, :, 1) = Pcc;
PC(:, :, 2) = Pcg;
PC(:, :, 3) = Pgc;
PC(:, :, 4) = Pgg;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot
x = (0 : (nx - 1)) * dx + ox;
z = (0 : (nz - 1)) * dz + oz;
subplot(221); imagesc(PC(:, :, 1)); colorbar;
xlabel('x (m)'); ylabel('z (m)'); title('Pcc', 'fontsize', 14);
subplot(222); imagesc(PC(:, :, 2)); colorbar;
xlabel('x (m)'); ylabel('z (m)'); title('Pcg', 'fontsize', 14);
subplot(223); imagesc(PC(:, :, 3)); colorbar;
xlabel('x (m)'); ylabel('z (m)'); title('Pgc', 'fontsize', 14);
subplot(224); imagesc(PC(:, :, 4)); colorbar;
xlabel('x (m)'); ylabel('z (m)'); title('Pgg', 'fontsize', 14);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Output gradient mask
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

par_str = strcat( 'n1=', num2str(n1), '\nn2=', num2str(n2), '\nn3=4', ...
                 '\no1=', num2str(o1), '\no2=', num2str(o2), ...
                 '\nd1=', num2str(d1), '\nd2=', num2str(d2), ...
                 '\ndata_format="', data_format, '"', ...
                 '\nlabel1="', label1, '"', '\nlabel2="', label2, '"', ...
                 '\nunit1="', unit1, '"', '\nunit2="', unit2, '"');

dir = '../../run/';
Smen_writersf(par_str, dir, 'projname5MTODO_PC', PC);

matfile = [rdir, 'PC.mat'];
save(matfile, 'PC');
