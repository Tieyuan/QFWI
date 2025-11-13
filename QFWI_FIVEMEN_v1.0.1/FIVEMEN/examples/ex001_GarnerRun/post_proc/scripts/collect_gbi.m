%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  collect_gbi.m: Collect the gradient-based inversion results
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

clear;clc

% Load geometry files
rdir = '../results/';
modelfile = [rdir, 'models.mat'];
load(modelfile);

% Specify (or override) parameters
npml = 20;
nt = 2600;
iter = 50;
rsf_prefix = '/ocean/projects/ees230022p/dkim8/RSFDATA//ex001_';
suffix = '';
f_dat = 'dat.rsf@';
f_syn = ['syn' suffix '.rsf@'];
f_J   = ['J'   suffix '.rsf@'];
f_Hc  = ['Hc'  suffix '.rsf@'];
f_Hg  = ['Hg'  suffix '.rsf@'];
f_Hdc = ['Hdc' suffix '.rsf@'];
f_Hdg = ['Hdg' suffix '.rsf@'];
f_Qf  = ['Qf'  suffix '.rsf@'];
f_c0f = ['c0f' suffix '.rsf@'];
matfile = [rdir, 'gbi_Qco.mat'];

% Load results from RSF files
dat   = rsf2mat([rsf_prefix, f_dat], [nrec, nt, nsrc], '');
syn   = rsf2mat([rsf_prefix, f_syn], [nrec, nt, nsrc, iter], '');
J     = rsf2mat([rsf_prefix, f_J],   [3, iter], '');
Hc_p  = rsf2mat([rsf_prefix, f_Hc],  [nz + npml * 2, nx + npml * 2, iter + 1], '');
Hg_p  = rsf2mat([rsf_prefix, f_Hg],  [nz + npml * 2, nx + npml * 2, iter + 1], '');
Hdc_p = rsf2mat([rsf_prefix, f_Hdc], [nz + npml * 2, nx + npml * 2, iter], '');
Hdg_p = rsf2mat([rsf_prefix, f_Hdg], [nz + npml * 2, nx + npml * 2, iter], '');
Qf    = rsf2mat([rsf_prefix, f_Qf],  [nz, nx], '');
c0f   = rsf2mat([rsf_prefix, f_c0f], [nz, nx], '');

% Strip PML sponges
Hc  = Hc_p(npml + 1  : end - npml, npml + 1 : end - npml, :);
Hg  = Hg_p(npml + 1  : end - npml, npml + 1 : end - npml, :);
Hdc = Hdc_p(npml + 1 : end - npml, npml + 1 : end - npml, :);
Hdg = Hdg_p(npml + 1 : end - npml, npml + 1 : end - npml, :);

% Save MAT file
% save(matfile, 'dat', 'syn', 'J', 'Hc_p', 'Hg_p', 'Hdc_p', 'Hdg_p', ...
%                 'Qf', 'c0f', 'Hc', 'Hg', 'Hdc', 'Hdg');
save(matfile, 'dat', 'J', 'Hc_p', 'Hg_p', 'Hdc_p', 'Hdg_p', ...
                'Qf', 'c0f', 'Hc', 'Hg', 'Hdc', 'Hdg');
