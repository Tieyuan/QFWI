%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_ricker.m: Generate a Ricker wavelet
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/13/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [w_stf] = Smen_ricker(dt, A, fricker, np)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       dt:         Time interval
%       A:          Amplitude
%       fricker:    Central frequency of the Ricker wavelet
%       np:         Number of central period (1/fricker) in this wavelet
%                   Recommend np = 3
% Output
%       w_stf:      Ricker wavelet
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nt_stf = ceil(1 / fricker * np / dt);
tp = nt_stf / 2. * dt;
ta_stf = (0 : (nt_stf - 1)) * dt;
c_stf = pi ^ 2 * fricker ^ 2 * (ta_stf - tp) .^ 2;
w_stf = A * (1 - 2 * c_stf) .* exp(-c_stf);
w_stf = w_stf(:);

end