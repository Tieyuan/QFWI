%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_SmoothGauss2d.m: Smooth a 2-D matrix with a Gaussian filter
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 08/21/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function m = Smen_SmoothGauss2d(m0, sigmax, sigmaz)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       m0:     Original 2-D matrix (image)
%       sigmax: Standard deviation (x-axis) of the Guassian filter
%       sigmaz: Standard deviation (z-axis) of the Guassian filter (optional)
% Output
%       m:      Smoothed matrix (image)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('sigmaz', 'var')
    sigmaz = sigmax;
end

f = Smen_Gauss2d(sigmax, sigmaz);   % Generate a 2-D Gaussian filter
N = size(f, 1);                     % Kernel size
np = ceil(N / 2 + 1);               % Sponge thickness
[nz0, nx0] = size(m0);              % Image size

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Padding the original image
nx = nx0 + np * 2;
nz = nz0 + np * 2;
mp = zeros(nz, nx);
mp((np + 1) : (np + nz0), (np + 1) : (np + nx0)) = m0;

% Left boundary
for ix = 1 : np
    mp((np + 1) : (np + nz0), ix) = m0(:, 1);
end

% Right boundary
for ix = (nx - np + 1) : nx
    mp((np + 1) : (np + nz0), ix) = m0(:, end);
end

% Top boundary
for iz = 1 : np
    mp(iz, :) = mp(np + 1, :);
end

% Bottom boundary
for iz = (nz - np + 1) : nz
    mp(iz, :) = mp(np + nz0, :);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Convolve with the Gaussian filter and crop
mps = conv2(mp, f, 'same');
m = mps((np + 1) : (np + nz0), (np + 1) : (np + nx0));
end