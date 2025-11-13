%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  gen_gmask.m: Generate gradient mask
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
% Generate gmask
gmask = zeros(nz, nx);
gmask(:, 16 : end - 15) = 1;
gmask = Smen_SmoothGauss2d(gmask, 2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot
x = (0 : (nx - 1)) * dx + ox;
z = (0 : (nz - 1)) * dz + oz;
imagesc(x, z, gmask, [0, 1]); colorbar
xlabel('x (m)'); ylabel('z (m)'); title('Gradient mask', 'fontsize', 14);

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

par_str = strcat( 'n1=', num2str(n1), '\nn2=', num2str(n2), ...
                 '\no1=', num2str(o1), '\no2=', num2str(o2), ...
                 '\nd1=', num2str(d1), '\nd2=', num2str(d2), ...
                 '\ndata_format="', data_format, '"', ...
                 '\nlabel1="', label1, '"', '\nlabel2="', label2, '"', ...
                 '\nunit1="', unit1, '"', '\nunit2="', unit2, '"');

dir = '../../run/';
bdir = '/ocean/projects/ees230022p/dkim8/RSFDATA//';
Smen_writersf(par_str, dir, 'ex001_gmask', gmask, bdir);

matfile = [rdir, 'gmask.mat'];
save(matfile, 'gmask');
