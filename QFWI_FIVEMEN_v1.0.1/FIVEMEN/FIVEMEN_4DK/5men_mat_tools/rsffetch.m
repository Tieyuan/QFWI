%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  rsffetch.m: Fetch a parameter from an RSF header file
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 08/25/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function qpar = rsffetch(rsffile, qstr, isstrpar)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
%       rsffile:	RSF file
%       qstr:       Name of the (quest) parameter to fetch
%       isstrpar:   Is the quest parameter a string or not (default=False)
% Output
%       qpar:       Fetched parameter (return 0 or '' if not exist)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~exist('isstrpar', 'var')
    isstrpar = false;
end

rsfpar = fileread(rsffile);
rsfpar = strsplit(rsfpar);
npar = length(rsfpar);

qstr = [qstr '='];

qpar = NaN;
for i = 1 : npar
    qloc = strfind(char(rsfpar(i)), qstr);
    if (~isempty(qloc))
        qstrpar = char(rsfpar(i));
        if isstrpar
            % qpar = qstrpar(qloc + length(qstr) + 1 : end - 1);
            qpar = qstrpar(qloc + length(qstr) : end);
            qpar = strip(qpar, '"');
        else
            qpar = str2double(qstrpar(qloc + length(qstr) : end));
        end
        % break;
    end
end

if isnan(qpar)
    if isstrpar
        qpar = '';
    else
        qpar = 0;
    end
end
end
