%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  collect_data.m: Collect the data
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

% Load model parameters
rdir = '../results/';
modelfile = [rdir, 'models.mat'];
load(modelfile);

% Specify (or override) parameters
nt = 2801;
ot = 0.;
fdat = '/ocean/projects/ees230022p/dkim8/RSFDATA//ex001_dat.rsf@';
matfile = [rdir, 'dat.mat'];

% Load data file
dat = rsf2mat(fdat, [nrec, nt, nsrc], '');

% Time axis
ta = ((1 : nt) - 1) * dt + ot;
ta = ta(:);

% save to mat file
save(matfile, 'dat', 'ta');
