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

function [m] = rsf2mat(bfile, dim, mfile, ofs)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       bfile:      Binary file
%       dim:        Dimension of the data
%       mfile:      Name of the .mat file to save the data
%                   Use '' if not to save
%       ofs:        offset of reading the binary
% Output
%       m:          Matlab matrix loaded from the RSF data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('ofs', 'var')
    ofs = 0;
end

Nm = 1;
for i = 1 : length(dim)
    Nm = Nm * dim(i);
end

fid = fopen(bfile, 'r');
fseek(fid, 4 * ofs, 'bof');
m = fread(fid, Nm, 'float');
m = reshape(m, dim);

if (mfile)
    save(mfile, 'm');
end

end