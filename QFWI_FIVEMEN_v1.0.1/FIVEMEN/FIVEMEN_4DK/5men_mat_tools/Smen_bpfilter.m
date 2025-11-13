%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_bpfilter.m: Band-pass filter (trapezoid)
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 12/01/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [dd] = Smen_bpfilter(d, dt, f1, f2, f3, f4, npad)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       d:              Original data with dimension (nt, n_rec)
%       dt:             Time interval
%       f1, f2, f3, f4: Corner frequency of the filter
%       npad:           Number of zeros padding at the beginning (optional)
% Output
%       dd:             Filtered data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Zero padding
if ~exist('npad', 'var')
    npad = 0;
end

nr = size(d, 2);
d = [zeros(npad, nr); d];

% Data dimension and the frequency axis
[nt, nr] = size(d);                 % Data dimension
f_vec = make_dual_dim(nt, dt);      % Generate the frequency axis

nf = nt;
fo = min(f_vec(:));
df = (max(f_vec(:)) - min(f_vec(:))) / (nt - 1);

% Corner frequency indices
i1 = round((f1 - fo) / df) + 1;
i2 = round((f2 - fo) / df) + 1;
i3 = round((f3 - fo) / df) + 1;
i4 = round((f4 - fo) / df) + 1;

% Filter in the frequency domain (only valid in the positive frequency)
filter = zeros(nf, 1);
filter(i1 : i2) = linspace(0, 1, i2 - i1 + 1);
filter(i2 : i3) = 1;
filter(i3 : i4) = linspace(1, 0, i4 - i3 + 1);
filter = ifftshift(filter);

% Initialization
dd = zeros(nt, nr);
Fdd = dd;

% Apply the band-pass filter
Fd = fft(d, [], 1);
for ir = 1 : nr
    Fdd(:, ir) = recons_conj(Fd(:, ir) .* filter);
end
dd = ifft(Fdd, [], 1);

% Remove the padded zeros
dd = dd(npad + 1 : end, :);
end