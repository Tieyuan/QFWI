
clear;clc
addpath('~/001_FIVEMEN/FIVEMEN/FIVEMEN_4DK/5men_mat_tools');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
nosrc = 74;

tmax = 0.45;
xmax = 188;

nsrc = 64;
nnr = 48*4;

f1 = 2;

dir0= sprintf('/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/06_bp_transp_f%01d/',f1);
dir1= sprintf('/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/07_gen_dmask_f%01d/',f1);
dir2= sprintf('/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/08_fkdip_resamp_f%01d/',f1);
bdir = [dir2, 'binary/'];

dip = 340.;
hfcutoff = 120;
msig = 4.;

%% Make directories
if ~exist(dir2, 'dir')
    mkdir(dir2)
end
if ~exist(bdir, 'dir')
    mkdir(bdir)
end

isrcfwi = 0;
for isrc = 1 : nosrc

    if (isrc ~= 26 && isrc ~= 27 && isrc ~= 28 && isrc ~= 29 && isrc ~= 30 && isrc ~= 36 && isrc ~= 37 && isrc ~= 46 && isrc ~= 49 && isrc ~= 65)

        isrcfwi = isrcfwi + 1;
        fprintf('Working on src #%.2i\n', isrc);
    
        % Loading data & fetch parameters
        idx = num2str(isrc, '%.2i');
        f0 = [dir0 'shot_' idx '.rsf'];
        nr = rsffetch(f0, 'n1');
        dr = rsffetch(f0, 'd1');
        or = rsffetch(f0, 'o1');
        nt = rsffetch(f0, 'n2');
        dt = rsffetch(f0, 'd2');
        ot = rsffetch(f0, 'o2');
        F_data = rsffetch(f0, 'in', true);
        b1 = rsf2mat(F_data, [nr, nt], '');

%% Trace kill in Line 1, Line 2, and Line 3
        if isrcfwi <= 25
           b1(3, :) = b1(3, :) .* 0.;
           b1(21, :) = b1(21, :) .* 0.;
           b1(31, :) = b1(31, :) .* 1.;
           b1(32, :) = b1(32, :) .* 0.;
           b1(33, :) = b1(33, :) .* 1.;
           b1(45, :) = b1(45, :) .* 0.;
           if isrcfwi == 14
              b1(3, :) = b1(3, :) .* 0.;
              b1(7, :) = b1(7, :) .* 0.;
              b1(21, :) = b1(21, :) .* 0.;
              b1(31, :) = b1(31, :) .* 1.;
              b1(32, :) = b1(32, :) .* 0.;
              b1(33, :) = b1(33, :) .* 1.;
              b1(45, :) = b1(45, :) .* 0.;
           end
        end
        if isrcfwi >= 26 && isrcfwi <= 40
           b1(2, :) = b1(2, :) .* 0.;
           b1(38, :) = b1(38, :) .* 0.;
           b1(41, :) = b1(41, :) .* 0.;
           b1(45, :) = b1(45, :) .* 0.;
           b1(47, :) = b1(47, :) .* 0.;
        end
        if isrcfwi >= 41
           b1(7, :) = b1(7, :) .* 0.;
           b1(8, :) = b1(8, :) .* 0.;
        end

        % Loading data & fetch parameters
        idx = num2str(isrcfwi, '%.2i');
        f0 = [dir1 'dmask_' idx '.rsf'];
        nr = rsffetch(f0, 'n1');
        dr = rsffetch(f0, 'd1');
        or = rsffetch(f0, 'o1');
        nnt = rsffetch(f0, 'n2');
        ndt = rsffetch(f0, 'd2');
        not = rsffetch(f0, 'o2');
        F_data = rsffetch(f0, 'in', true);
        d1 = rsf2mat(F_data, [nr, nnt], '');

        d2 = imresize(d1, [nnr, nt], 'bicubic');
        b2 = imresize(b1, [nnr, nt], 'bicubic');
        Fb2 = fft2(b2);
        Fb2_shifted = fftshift(Fb2);

        mask = ones(nnr, nt);
        for it = 1 : nt
            for irec = 1 : nnr
	        dx = (it - nt/2 + 1) ./ tmax;
                dz = (irec - nnr / 2 + 1) ./ xmax;
	        if abs(dx ./ dz) < dip
	           mask(irec, it) = 0.;
	        end
	        if abs(dx) > hfcutoff
	           mask(irec, it) = 0.;
	        end
            end
        end
        mask_sm = imgaussfilt(mask, msig);

        Fb2_shifted_filt = Fb2_shifted .* mask_sm;
        Fb2_filt = ifftshift(Fb2_shifted_filt);
        b3 = real(ifft2(Fb2_filt));
        b4 = imresize(b3, [nr, nnt], 'bicubic');

        norm = 0;
        for irec = 1 : nr
            for it = 1 : nnt
                norm = norm + (b4(irec, it) .* d1(irec, it)) .^ 2;
            end
        end
        norm = sqrt(norm);
        b5 = b4 ./ (norm + 1.e-10);
	
        %Output RSF and BIN files
        o1 = or;
    	o2 = not;
	n1 = nr;
	n2 = nnt;
	d1 = dr;
	d2 = ndt;
	data_format = 'native_float';
	label1 = 'Trace';
	label2 = 'Time';
	unit1 = '#';
	unit2 = 's';

	par_str = strcat( 'n1=', num2str(n1), '\nn2=', num2str(n2), ...
                 '\no1=', num2str(o1), '\no2=', num2str(o2), ...
                 '\nd1=', num2str(d1), '\nd2=', num2str(d2), ...
                 '\ndata_format="', data_format, '"', ...
                 '\nlabel1="', label1, '"', '\nlabel2="', label2, '"', ...
                 '\nunit1="', unit1, '"', '\nunit2="', unit2, '"');

             
	rsffilepath = sprintf('shot_%02d',isrcfwi);
	Smen_writersf(par_str, dir2, rsffilepath, b5, bdir);
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
