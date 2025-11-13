/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_k_axis.c: Set up wavenumber axes (kx and kz)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_k_axis(int nx, int nz, float dx, float dz, float *kx, float *kz)
/*< Set up wavenumber axes (kx and kz) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx: number of grid points on the x axis
     *      nz: number of grid points on the z axis
     *      dx: grid interval of the x axis
     *      dz: grid interval of the z axis
     *  Output
     *      kx: wavenumber axis (x)
     *      kz: wavenumber axis (z)
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float dkx, dkz;

    // Setup kx axis
    dkx = 2. * SF_PI / (dx * nx);
    kx[0] = 0;
    for (ix = 1; ix < (nx + 1) / 2; ix++) {
        kx[ix] = ix * dkx;
        kx[nx - ix] = -ix * dkx;
    }
    if(nx % 2 == 0) kx[nx / 2] = (nx / 2) * dkx;

    // Setup kz axis
    dkz = 2. * SF_PI / (dz * nz);
    kz[0] = 0;
    for (iz = 1; iz < (nz + 1) / 2; iz++) {
        kz[iz] = iz * dkz;
        kz[nz - iz] = -iz * dkz;
    }
    if(nz % 2 == 0) kz[nz / 2] = (nz / 2) * dkz;
}