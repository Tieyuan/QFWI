%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_Gauss2d.m: Generate a 2-D Gaussian filter
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 08/21/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function f = Smen_Gauss2d(sigmax, sigmaz)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       sigmax: Standard deviation (x-axis) of the Guassian filter
%       sigmaz: Standard deviation (z-axis) of the Guassian filter (optional)
% Output
%       f:      The Gaussian filter
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('sigmaz', 'var')
    sigmaz = sigmax;
end

N = ceil(max(sigmax, sigmaz) * 3);
[x, y] = meshgrid(round(-N / 2) : round(N / 2), round(-N / 2) : round(N / 2));
f = exp(-x .^ 2 / (2 * sigmax ^ 2) - y .^ 2 / (2 * sigmaz ^ 2));
f = f ./ sum(f(:));
end