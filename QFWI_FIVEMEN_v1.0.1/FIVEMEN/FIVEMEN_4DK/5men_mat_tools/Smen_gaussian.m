%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_gaussian.m: Generate a Gaussian wavelet
%
%  Copyright (C) 2022 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/11/2022
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [w_stf] = Smen_gaussian(dt, A, f, np)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       dt: Time interval
%       A:  Amplitude
%       f:  Corner frequency (half amplitude) of the Gaussian wavelet
%       np: Number of corner period (1 / f) in this wavelet
%           Recommend np = 3
% Output
%       w_stf:      Ricker wavelet
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

RATIO = 0.1878;
% f = f / RATIO;
sig = 1 / (f / RATIO);

nt_stf = ceil(1 / f * np / dt);
tp = nt_stf / 2. * dt;
ta_stf = (0 : (nt_stf - 1)) * dt;

w_stf = A * exp(-(ta_stf - tp) .^ 2 / (2 * sig ^ 2));
w_stf = w_stf(:);

end