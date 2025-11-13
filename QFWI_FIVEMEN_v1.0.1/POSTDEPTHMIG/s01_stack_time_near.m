clear; clc
addpath('~/001_FIVEMEN/FIVEMEN/FIVEMEN_4DK/5men_mat_tools');

% Follow Forbriger et al., 2014, GJI
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% User parameters
nosrc = 74;      % Number of sources
ncmp = 251;
dcmp = 2.;
ocmp = 0.;
nt = 3600;
dt = 0.000125;
ot = 0.;
nearoff = 6.;
faroff = 40.;
dir0 = '/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/05_zeropad/';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Go through all the shots
    
% Loading data & fetch parameters
f0 = ['./src.rsf'];
nsrc = rsffetch(f0, 'n2');
dsrc = rsffetch(f0, 'd2');
osrc = rsffetch(f0, 'o2');
F_data = rsffetch(f0, 'in', true);
lsrc = rsf2mat(F_data, [2, nsrc], '');
    
f0 = ['./rec.rsf'];
nr = rsffetch(f0, 'n2');
dr = rsffetch(f0, 'd2');
or = rsffetch(f0, 'o2');
F_data = rsffetch(f0, 'in', true);
lr = rsf2mat(F_data, [2, nr, nsrc], '');

f0 = ['./topo.rsf'];
nx = rsffetch(f0, 'n1');
dx = rsffetch(f0, 'd1');
ox = rsffetch(f0, 'o1');
F_data = rsffetch(f0, 'in', true);
topo = rsf2mat(F_data, [nx, 1], '');

offset = ones(nr .* nsrc);
cmp = ones(nr .* nsrc);
icmp = ones(nr .* nsrc);
%idx = ones(nr .* nsrc);
%ffid = ones(nr .* nsrc);
stack = zeros(nt, ncmp);

for isrc = 1 : nsrc
    for ir = 1 : nr
	itrc = ir + (isrc - 1) .* nr;
	offset(itrc) = abs(lr(1, ir, isrc) - lsrc(1, isrc));
	cmp(itrc) = 0.5 .* (lr(1, ir, isrc) + lsrc(1, isrc));
	icmp(itrc) = round(cmp(itrc) ./ dcmp) + 1;
%	idx(itrc) = itrc;
%	ffid(itrc) = icmp(itrc) .* 10000 + offset(itrc);
    end
end

%for i = 1 : nr .* nsrc -1
%    for j = i + 1 : nr .* nsrc
%	if (ffid(i) > ffid(j))
%           tmp_idx = icmp(i);
%	   icmp(i) = icmp(j);
%	   icmp(j) = tmp_idx;
%
%	   tmp_idx = idx(i);
%	   idx(i) = idx(j);
%	   idx(j) = tmp_idx;
%
%	   tmp_idx = offset(i);
%	   offset(i) = offset(j);
%	   offset(j) = tmp_idx;
%
%	   tmp_idx = cmp(i);
%	   cmp(i) = cmp(j);
%	   cmp(j) = tmp_idx;
%	end
%    end 
%end

isrc = 0;
for iosrc = 1 : nosrc
    if (iosrc ~= 26 && iosrc ~= 27 && iosrc ~= 28 && iosrc ~= 29 && iosrc ~= 30 && iosrc ~= 36 && iosrc ~= 37 && iosrc ~= 46 && iosrc ~= 49 && iosrc ~= 65)
       fprintf('Working on src #%.2i\n', iosrc);
       isrc =  isrc + 1;
       idx = num2str(iosrc, '%.2i');
       f0 = [dir0 'shot_' idx '.rsf'];
       F_data = rsffetch(f0, 'in', true);
       d0 = rsf2mat(F_data, [nt, nr], '');
       for ir = 1 : nr
	   itrc =  ir + (isrc - 1) .* nr;
           recshift = -((topo(round(lr(1, ir, isrc) ./ 1.) + 1, 1) - topo(round(cmp(itrc) ./ 1. + 1),1)) + (topo(round(lsrc(1, isrc) ./ 1.) + 1, 1) - topo(round(cmp(itrc) ./ 1. + 1),1))) ./ 500.;
	   norm = 0;
	   for it =  1 : nt
              if (offset(itrc) >= nearoff && offset(itrc) <= faroff)
		 norm = norm + d0(it, ir) .^ 2;
              end
	   end
	   norm = sqrt(norm);
	   for it =  1 : nt
              if (offset(itrc) >= nearoff && offset(itrc) <= faroff)
		 if (it + round(recshift ./ dt) <= nt && it + round(recshift ./ dt) >= 1)
                 stack(it + round(recshift ./ dt), icmp(itrc)) = stack(it + round(recshift ./ dt), icmp(itrc)) + d0(it, ir) ./ (norm + 1.e-10);
              
		 end
              end
	   end
	end
    end
end

for i = 1 : ncmp
    norm = 0;
    for it = 1 : nt
        norm = norm + stack(it, i) .^ 2;
    end
    norm = sqrt(norm);
    for it = 1 : nt
	stack(it, i) = stack(it, i) ./ (norm + 1.e-10);
    end
end
% Write into the rsf file
f1 = ['stack_time_near'];
par_str = strcat('n1=', num2str(nt), '\nd1=', num2str(dt), '\no1=', num2str(ot), ...
                     '\nlabel1="Time"', '\nunit1="s"', ...
                     '\nn2=', num2str(ncmp), '\nd2=', num2str(dcmp ./ 1000.), '\no2=', num2str(ocmp), ...
                     '\nlabel2="Trace"', '\nunit2="#"', ...
                     '\ndata_format="native_float"');
dir1 = './';    % path
bdir = '/jet/home/dkim8/RSFDATA/';    % binary path
Smen_writersf(par_str, dir1, f1, stack, bdir);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
