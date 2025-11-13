%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_writersf.m: Write the RSF and its corresponding binary file
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 08/19/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Smen_writersf(par_str, dir, fname, m, lpwd)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       par_stf:    Parameter string in the RSF file
%       dir:        Relative path for the binary and the RSF files
%       fname:      Name of the RSF/BIN files (without extension)
%       m:          the data to be written into the binary file
%       lpwd:       the Linux path of working directory (designed for WSL)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('lpwd', 'var')
    lpwd = pwd;
end

fbin = [dir fname '.bin'];
frsf = [dir fname '.rsf'];

fid = fopen(fbin, 'wb');
fwrite(fid, m, 'float');
fclose(fid);

fid = fopen(frsf, 'w');
fprintf(fid, [par_str '\nin=' lpwd '/' fbin]);
fclose(fid);
end