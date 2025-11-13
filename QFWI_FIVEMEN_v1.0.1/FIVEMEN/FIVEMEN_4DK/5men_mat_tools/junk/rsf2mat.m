%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  rsf2mat.m: Convert RSF file (bfile) to matrix and save it to MAT file (optional)
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/13/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [m] = rsf2mat(bfile, dim, mfile)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       bfile:      Binary file
%       dim:        Dimension of the data
%       mfile:      Name of the .mat file to save the data
%                   Use '' if not to save
% Output
%       m:          Matlab matrix loaded from the RSF data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fid = fopen(bfile, 'r');
m = fread(fid, 'float');
m = reshape(m, dim);

if (mfile)
    save(mfile, 'm');
end

end