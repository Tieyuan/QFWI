%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  Smen_writersf.m: Write the RSF and its corresponding binary file
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>a
%  Last update: 08/25/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Smen_writersf(par_str, hdir, fname, m, bdir)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       par_stf:    Parameter string in the RSF file
%       hdir:       Relative path for the RSF header file
%       fname:      Name of the RSF/BIN files (without extension)
%       m:          The data to be written into the binary file
%       bdir:       Absolute path of the binary file (default=hdir)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('bdir', 'var')
    bdir = [pwd , '/' hdir];
end

if ~exist(bdir, 'dir')
    mkdir(bdir);
end

fbin = [bdir fname '.bin'];
frsf = [hdir fname '.rsf'];

fid = fopen(fbin, 'wb');
fwrite(fid, m, 'float');
fclose(fid);

fid = fopen(frsf, 'w');
fprintf(fid, [par_str '\nin=' fbin]);
fclose(fid);
end