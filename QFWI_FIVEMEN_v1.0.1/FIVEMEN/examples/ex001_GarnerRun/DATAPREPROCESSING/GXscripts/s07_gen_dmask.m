
clear;clc
addpath('~/001_FIVEMEN/FIVEMEN/FIVEMEN_4DK/5men_mat_tools');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid Geometry
nr = 48;
nt = 7201;
nosrc = 74;
nsrc = 64;
dr = 1;
dt = 0.000125 ./ 2;

f1 = 2;

dir0= sprintf('/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/06_bp_transp_f%01d/',f1);
dir1= sprintf('/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/07_gen_dmask_f%01d/',f1);
dir2= sprintf('/ocean/projects/ees230022p/dkim8/RSFDATA/');
bdir = [dir1, 'binary/'];

L = 800;
r = 1.;
tw = tukeywin(L, r);
twh = tw(L/2 + 1:end);
twl = tw(1:L/2);

it0 = 1400; % 1600 for f1, 1400 for f2, 1200 for f3
mhv = 2400;
mlv = 600;

%% Make directories
if ~exist(dir1, 'dir')
    mkdir(dir1)
end
if ~exist(bdir, 'dir')
    mkdir(bdir)
end

% Read models from binary files
lsrc = zeros(2, nsrc);
lrec = zeros(2, nr * nsrc);
binaryfile1path = [dir2, sprintf('src.bin')];
binaryfile2path = [dir2, sprintf('rec.bin')];
fid1 = fopen(binaryfile1path);
fid2 = fopen(binaryfile2path);
if (fid1 == -1) || (fid2 == -1)
   error('Cannot open the file.');
end
lsrc = fread(fid1, [2, nsrc], 'single');
lrec = fread(fid2, [2, nr * nsrc], 'single');
fclose(fid1);
fclose(fid2);

isrcfwi = 0;
for isrc = 1 : nosrc
    if (isrc ~= 26 && isrc ~= 27 && isrc ~= 28 && isrc ~= 29 && isrc ~= 30 && isrc ~= 36 && isrc ~= 37 && isrc ~= 46 && isrc ~= 49 && isrc ~= 65)
       isrcfwi = isrcfwi + 1;
       mask = ones(nr, nt);
       kmask = ones(nr, nt);
       nmask = ones(nr, nt);
       snmask = ones(nr, nt);
       nlsrc = 0;
       for irec = 1 : nr
           h = sqrt((lsrc(1, isrcfwi) - lrec(1, irec + (isrcfwi - 1) * nr))^2 + (lsrc(2, isrcfwi) - lrec(2, irec + (isrcfwi - 1) * nr))^2);
	   if h < 2.5
              nlsrc = irec;
	   end
       end
       if isrcfwi == 25
          nlsrc = 49;
       end
       for irec = 1 : nr
           %h = sqrt((lsrc(1, isrcfwi) - lrec(1, irec + (isrcfwi - 1) * nr))^2 + (lsrc(2, isrcfwi) - lrec(2, irec + (isrcfwi - 1) * nr))^2);
	   h = abs(nlsrc - irec) * 4;
           itm = (it0 + ceil(h / mlv / dt));
	   if itm < nt && itm > 1
              for it = itm + 1 : nt
                  mask(irec, it) = 0;
              end	
              for it = itm : itm + L/2 - 1
	          if it < nt && it > 1
                     mask(irec, it) = twh(it - itm + 1);
	          end
              end	
	   end
       end
       for irec = 1 : nr
           %h = sqrt((lsrc(1, isrcfwi) - lrec(1, irec + (isrcfwi - 1) * nr))^2 + (lsrc(2, isrcfwi) - lrec(2, irec + (isrcfwi - 1) * nr))^2);
	   h = abs(nlsrc - irec) * 4;
           itm = (it0 + ceil(h / mhv / dt));
	   if itm < nt && itm > 1
              for it = 1: itm - 1
                  kmask(irec, it) = 0;
              end	
              for it = itm - L/2 + 1 : itm
	          if it < nt && it > 1
                     kmask(irec, it) = twl(it - itm + L/2);
	          end
              end	
	   end
       end
       for irec = 1 : nr
           for it = 1: nt
               nmask(irec, it) = kmask(irec, it) .* mask(irec, it);
           end	    
       end
       snmask = imgaussfilt(nmask, 1.);
       for irec = 1 : nr
           h = sqrt((lsrc(1, isrcfwi) - lrec(1, irec + (isrcfwi - 1) * nr))^2 + (lsrc(2, isrcfwi) - lrec(2, irec + (isrcfwi - 1) * nr))^2);
	   if irec == 3
	      snmask(irec, :) = 0;
           end
	   if irec == 46
	      snmask(irec, :) = 0;
           end
	   if irec == 1
	      snmask(irec, :) = 0;
           end
	   if irec == 2
	      snmask(irec, :) = 0;
           end
	   if irec == 47
	      snmask(irec, :) = 0;
           end
	   if irec == 48
	      snmask(irec, :) = 0;
           end
	   if h <= 46
	      snmask(irec, :) = 0;
           end
	   if lrec(1, irec + (isrcfwi - 1) * nr) < 0
	      snmask(irec, :) = 0;
           end
	   if lrec(1, irec + (isrcfwi - 1) * nr) > 500
	      snmask(irec, :) = 0;
           end
       end

       par_str = strcat('n1=', num2str(nr), '\nn2=', num2str(nt), ...
                         '\nd1=', num2str(dr), '\nd2=', num2str(dt),...
                         '\no1=0', '\no2=0', ...
                         '\nunit1="#"', ...
                         '\nunit2="s"', ...
                         '\nlabel1="Trace"', '\nlabel2="Time"', ...
                         '\ndata_format="native_float"');

       rsffile1path = sprintf('dmask_%02d',isrcfwi);
       Smen_writersf(par_str, dir1, rsffile1path, snmask, bdir);
   end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
