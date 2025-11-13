%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  make_dual_dim.m: Generate a dual (Fourier dimension for a time series.
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 11/29/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function f_vec = make_dual_dim(Nt, dt)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       Nt:    Length of the time series
%       dt:    Interval of the time series
% Output
%       f_vec: vector of the Fourier dimension axis
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if rem(Nt, 2) == 0
    f_vec = (-Nt/2 : (Nt/2 - 1))' / Nt;
else
    f_vec = (-(Nt-1)/2 : (Nt-1)/2)' / Nt;
end

f_vec(floor(Nt / 2) + 1) = 0;
f_vec = f_vec ./ dt;
f_vec = f_vec(:);