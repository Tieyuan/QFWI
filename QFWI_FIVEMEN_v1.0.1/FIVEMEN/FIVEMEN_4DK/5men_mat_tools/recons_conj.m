%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  recons_conj.m: Reconstruct the (negative part of the) spectrum based on
%  the conjugate relation
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 11/29/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function fr = recons_conj(f)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       f:  Input spectrum (before fftshift)
% Output
%       fr: Reconstructed spectrum with the conjugate relation.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

N = length(f);

if rem(N, 2) == 0
    nh = (N - 2) / 2;
    fp = f(2 : (nh+1));
    fn = flip(conj(fp));
    fr = [real(f(1)); fp(:); real(f(nh+2)); fn(:)];
else
    nh = (N - 1) / 2;
    fp = f(2 : (nh+1));
    fn = flip(conj(fp));
    fr = [real(f(1)); fp(:); fn(:)];
end
fr = reshape(fr, size(f));