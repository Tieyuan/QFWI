%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  gen_dmi.m: Generate the inverse of a 2 * 2 block-diagonal matrix
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 02/08/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [HI1, HI2, HI3, HI4] = gen_dmi(A, B, C, D)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input/Output
%   |HI1  HI2|         |A    B| 
%   |        |  = inv( |      |)
%   |HI3  HI4|         |C    D|
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

n = length(A(:));

HI1 = zeros(size(A));
HI2 = zeros(size(A));
HI3 = zeros(size(A));
HI4 = zeros(size(A));

for i = 1 : n
    HI1(i) = 1 / (A(i) - B(i) / D(i) * C(i));
    HI2(i) = -1 / (A(i) - B(i) / D(i) * C(i)) * B(i) / D(i);
    HI3(i) = -1 / D(i) * C(i) / (A(i) - B(i) / D(i) * C(i));
    HI4(i) = 1 / D(i) + 1 / D(i) * C(i) / (A(i) - B(i) / D(i) * C(i)) * B(i) / D(i);
end

HI1(isnan(HI1)) = 0;
HI2(isnan(HI2)) = 0;
HI3(isnan(HI3)) = 0;
HI4(isnan(HI4)) = 0;

end