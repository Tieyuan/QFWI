%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
% 
%  gen_dmask.m: Generate data mask
%
%  Copyright (C) 2021 The Pennsylvania State University
%  Unauthorized copying of this file, via any medium is strictly prohibited
%  Proprietary and confidential
% 
%  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
%  Last update: 01/13/2021
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;clc
addpath('../../../../FIVEMEN_4DK/5men_mat_tools');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% User parameters
c_sr = 1501;        % Velocity at source/receiver depth
t0 = 0.2;       % (t0 + t_stf) will be the muting point when offset=0
nhham = 5;      % half length of hamming window (for mask tapering)
isrc_plot = 3;  % Source index for plotting

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load data and geometry files
rdir = '../results/';
modelfile = [rdir, 'models.mat'];
datfile   = [rdir, 'dat.mat'];
mod = load(modelfile);
load(datfile);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure out parameters
nsrc = size(dat, 3);
nrec = size(dat, 1);
nt = size(ta, 1);
dt = (ta(end) - ta(1)) / (nt - 1);
ot = ta(1);
nt_stf = mod.nt_stf;
src = mod.src;
rec = mod.rec;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Linear (w/ offset) mute trace-by-trace
mask = zeros(size(dat));            % Mask initialization
ham = hamming(nhham * 2 + 1);       % Hamming window for tapering
for isrc = 1 : nsrc
    for irec = 1 : nrec
        
        h = sqrt(sum((src(:, isrc) - rec(:, irec, isrc)) .^ 2));	% offset
        t_mute = h / c_sr + (nt_stf - 1) * dt + t0;                 % mute time
        it_mute = round((t_mute - ot) / dt) + 1;                    % mute index
        
        if it_mute >= nt
            continue;
        end
        
        % Mask of this trace
        m_trace = ones(nt, 1);
        m_trace(1 : it_mute) = 0;
        m_trace_pad = [zeros(nhham, 1); m_trace; ones(nhham, 1)];
        m_trace_taper = conv(m_trace_pad, ham, 'valid') / sum(ham);
        mask(irec, :, isrc) = m_trace_taper;
    end
end
dm = dat .* mask;   % Apply the mask

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot
vlim = max(abs(reshape(dm(:, :, isrc_plot), [], 1))) * .5e-0;
subplot(131);
imagesc((1 : nrec), ta, mask(:, :, isrc_plot)', [0, 1]); colorbar;
xlabel('Receiver index'); ylabel('Time (s)');
subplot(132);
imagesc((1 : nrec), ta, dat(:, :, isrc_plot)', [-vlim, vlim]); colorbar;
xlabel('Receiver index'); ylabel('Time (s)');
subplot(133);
imagesc((1 : nrec), ta, dm(:, :, isrc_plot)', [-vlim, vlim]); colorbar;
xlabel('Receiver index'); ylabel('Time (s)');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Output mask

dir = '../../run/';
par_str = strcat( 'n1=', num2str(nrec), '\nd1=1', '\no1=0', ...
                  '\nlabel1="Trace"', '\nunit1="#"', ...
                  '\nn2=', num2str(nt), '\nd2=', num2str(dt), '\no2=', num2str(ot), ...
                  '\nlabel2="Time"', '\nunit2="s"', ...
                  '\nn3=', num2str(nsrc), '\nd3=1', '\no3=0', ...
                  '\nlabel3="Source"', '\nunit3="#"', ...
                  '\ndata_format="native_float"');

Smen_writersf(par_str, dir, 'projname5MTODO_dmask', mask);

matfile = [rdir, 'dmask.mat'];
dmask = mask;
save(matfile, 'dmask');
