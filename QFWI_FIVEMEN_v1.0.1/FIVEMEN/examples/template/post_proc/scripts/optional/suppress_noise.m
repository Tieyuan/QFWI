clear;clc

model_file = '../results/models.mat';
ker_file = '../results/kernel_dx25_dt1e3_8Hz.mat';
PC_file = '../results/PC.mat';
% gbi_file = '../results/gbi_Qco.mat';

load(model_file);
load(PC_file);
kdat = load(ker_file);

npml = 20;
i_sigma_x = 2;
i_sigma_z = 2;
fc = 50;

nx0 = nx;
nz0 = nz;
nx = nx0 + npml * 2;
nz = nz0 + npml * 2;
K = kdat.Kc_pml;

P = zeros(nz, nx);
P(npml + 1 : end - npml, npml + 1 : end - npml) = PC(:, :, 1);
PK = P .* K;

% imagesc(K); colorbar
% wavenumber domain 
Kk = fftshift(fft2(K));
kx_vec = make_dual_dim(nx, dx);
kz_vec = make_dual_dim(nz, dz);
kx_vec = kx_vec * 2 * pi;
kz_vec = kz_vec * 2 * pi;

k = zeros(nz, nx);
for ix = 1 : nx
    for iz = 1 : nz
        k(iz, ix) = sqrt(kz_vec(iz) .^ 2 + kx_vec(ix) .^ 2);
    end
end

cmax = max(c0t(:));
fcx = 70;
fcz = 1e4;
kcx = 2 * pi * fcx / cmax;
kcz = 2 * pi * fcz / cmax;
kfilter = zeros(size(k));

for ix = 1 : nx
    for iz = 1 : nz
        if (abs(kx_vec(ix)) <= kcx && abs(kz_vec(iz)) <= kcz)
            kfilter(iz, ix) = 1;
        else
            kfilter(iz, ix) = 0;
        end
    end
end

% kfilter = imgaussfilt(kfilter, 6);
% imagesc(kx_vec, kz_vec, kfilter); colorbar


kcx = min(kcx, max(kx_vec(:)));
kcz = min(kcz, max(kz_vec(:)));
kfilter = setup_hor_filter(nx, nz, kcx, kcz, kx_vec, kz_vec);
imagesc(kx_vec, kz_vec, kfilter); colorbar

Kk = fftshift(fft2(K));
fKk = Kk .* kfilter;
fK = real(ifft2(ifftshift(fKk)));
PfK = P .* fK;
v = 1e-10;
vlim = [-v, v];
subplot(131); imagesc(P .* K, vlim); colorbar;
subplot(132); imagesc(P .* fK, vlim); colorbar;
subplot(133); imagesc(P .* (K - fK), vlim); colorbar;

% Smooth
i_sigma_x = 2;
i_sigma_z = .5;
[nrx_gf, nrz_gf, gf] = setup_Gaussian_filter(i_sigma_x, i_sigma_z);
[SPfK] = apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, PfK);
clf; imagesc(SPfK); colorbar;
