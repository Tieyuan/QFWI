/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_k_power.c: Set up the power of wavenumber
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <math.h>

void setup_k_power(int nx, int nz, float p, float *kx, float *kz, float **kp)
/*< Set up the power of wavenumber >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx: number of grid points on the x axis
     *      nz: number of grid points on the z axis
     *      p:  wavenumber power
     *      kx: wavenumber axis (x)
     *      kz: wavenumber axis (z)
     *  Output
     *      kp: the power of wavenumber
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float k;

    // Setup the |k|^p array
    #pragma omp parallel for private(ix, iz, k)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            k = sqrt(kx[ix] * kx[ix] + kz[iz] * kz[iz]);
            kp[ix][iz] = pow(k, p);
        }
    }
    
    if (p < 0)  kp[0][0] = 0;    
}
