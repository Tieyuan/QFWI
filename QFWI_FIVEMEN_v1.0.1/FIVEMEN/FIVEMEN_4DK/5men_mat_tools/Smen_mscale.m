%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_mscale.m: Compute the model parameter scaling coefficient
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/13/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [c_a, c_d, g_a, g_d] = Smen_mscale(c0mu, c0ml, Qu, Ql, f0, f0m)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       c0mu: Upper limit (roughly) of phase velocity
%       c0ml: Lower limit (roughly) of phase velocity
%       Qu:   Upper limit (roughly) of Q
%       Ql:   Lower limit (roughly) of Q
%       f0:   Computing reference frequency
%       f0m:  Model reference frequency
% Output
%       c_a:  Velocity average
%       c_d:  Velocity deviation
%       g_a:  Attenuation average
%       g_d:  Attenuation deviation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

g_u = atan(1 / Ql) / pi;
g_l = atan(1 / Qu) / pi;
g_a = (g_u + g_l) / 2;
g_d = (g_u - g_l) / 2;
c_u = c0mu * (f0 / f0m)^g_a * cos(pi * g_a / 2);
c_l = c0ml * (f0 / f0m)^g_a * cos(pi * g_a / 2);
c_a = (c_u + c_l) / 2;
c_d = (c_u - c_l) / 2;

end