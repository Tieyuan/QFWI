/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_kspace_for.c: Set up the wavenumber space (fivemen_for)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void setup_kspace_for()
/*< Set up the wavenumber space (fivemen_for) >*/
{
    extern int nx, nz;
    extern float dx, dz;
    extern float *kx, *kz;
    extern float **k, **kinv;
    
    // Setup wavenumber axes (kx and kz)
    kx = sf_floatalloc(nx);
    kz = sf_floatalloc(nz);
    setup_k_axis(nx, nz, dx, dz, kx, kz);

    // Setup the powers of wavenumber (k and k^(-1))
    k    = sf_floatalloc2(nz, nx);
    kinv = sf_floatalloc2(nz, nx);
    setup_k_power(nx, nz, 1,  kx, kz, k);
    setup_k_power(nx, nz, -1, kx, kz, kinv);
}