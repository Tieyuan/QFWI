/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_kspace_ker.c: Set up the wavenumber space (fivemen_ker)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/02/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void setup_kspace_ker()
/*< Set up the wavenumber space (fivemen_ker) >*/
{
    extern int nx, nz;
    extern float dx, dz;
    extern float *kx, *kz;
    extern float **k, **kinv, **k2, **k3;
    
    // Setup wavenumber axes (kx and kz)
    kx = sf_floatalloc(nx);
    kz = sf_floatalloc(nz);
    setup_k_axis(nx, nz, dx, dz, kx, kz);

    // Setup the powers of wavenumber (k, k^(-1), k^2 and k^3)
    k    = sf_floatalloc2(nz, nx);
    kinv = sf_floatalloc2(nz, nx);
    k2   = sf_floatalloc2(nz, nx);
    k3   = sf_floatalloc2(nz, nx);
    setup_k_power(nx, nz, 1,  kx, kz, k);
    setup_k_power(nx, nz, -1, kx, kz, kinv);
    setup_k_power(nx, nz, 2,  kx, kz, k2);
    setup_k_power(nx, nz, 3,  kx, kz, k3);
}