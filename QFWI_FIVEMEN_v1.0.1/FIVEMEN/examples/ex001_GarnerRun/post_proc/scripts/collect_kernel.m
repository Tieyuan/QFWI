%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  collect_kernel.m: Collect the Frechet kernels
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


% Load geometry files
rdir = '../results/';
modelfile = [rdir, 'models.mat'];
load(modelfile);

% Specify (or override) parameters
npml = 20;
f_Kc = '/ocean/projects/ees230022p/dkim8/RSFDATA//ex001_Kc.rsf@';
f_Kg = '/ocean/projects/ees230022p/dkim8/RSFDATA//ex001_Kg.rsf@';

matfile = [rdir, 'kernel.mat'];

% Load kernel file
Kc_pml = rsf2mat(f_Kc, [nz + npml * 2, nx + npml * 2], '');
Kg_pml = rsf2mat(f_Kg, [nz + npml * 2, nx + npml * 2], '');

% Strip PML sponges
Kc = Kc_pml(npml + 1 : end - npml, npml + 1 : end - npml);
Kg = Kg_pml(npml + 1 : end - npml, npml + 1 : end - npml);

% Save MAT file
save(matfile, 'Kc', 'Kg', 'Kc_pml', 'Kg_pml');
