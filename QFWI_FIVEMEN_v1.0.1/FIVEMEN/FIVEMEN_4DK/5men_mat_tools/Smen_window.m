%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_window.m: Window a time series with cosine taper
%
%  Copyright (C) 2022 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/12/2022
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [w, dw] = Smen_window(d, t1, t2, ot, dt, r)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       d:  Original time series
%       t1: Beginning of the window
%       t2: End of the window
%       ot: Origin of the time axis
%       dt: Sampling time interval
%       r:  Radius of the cosine taper (time not grid points)
% Output
%       w:  Time window
%       dw: Windowed time series
% 
% Theory
%   f(t) =  0                                       for t <= t1 - r;
%           1/2 * (1 - cos(pi * (t - t1 + r) / r))  for t1 - r < t <= t1;
%           1                                       for t1 < t <= t2;
%           1/2 * (1 - cos(pi * (t2 - t + r) / r))  for t2 < t <= t2 + r;
%           0                                       for t2 + r < t
%   
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initialization
nt = length(d);
ta = reshape((0 : (nt - 1)) * dt + ot, size(d));
w = zeros(size(ta));

% Generate the window series with cosine taper
for i = 1 : nt
    t = ta(i);
    if ((t > t1 - r) && (t <= t1))
        w(i) = 1/2 * (1 - cos(pi * (t - t1 + r) / r));
    elseif ((t > t1) && (t <= t2))
        w(i) = 1;
    elseif ((t > t2) && (t <= t2 + r))
        w(i) = 1/2 * (1 - cos(pi * (t2 - t + r) / r));
    end
end

% Window the data
dw = d .* w;

end