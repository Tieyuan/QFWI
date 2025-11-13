/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  tukey2d.c: Generate a 2-D Tukey window
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void tukey2d(int nx, int nz, float lp_alpha, float kc, float **k, float **filter)
/*< Generate a 2-D Tukey window >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:       number of grid points on the x axis
     *      nz:       number of grid points on the z axis
     *      lp_alpha: Tukey filter coefficient
     *      kc:       cut-off wavenumber
     *      k:        wavenumber |k|
     *  Output
     *      filter:   2-D Tukey window
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float fil1, fil2;
    
    #pragma omp parallel for private(ix, iz, fil1, fil2)
    for (ix = 0; ix < nx; ix++){
        for (iz = 0; iz < nz; iz++) {
            fil1 = 0.5 * (1 + cos(SF_PI * (2/lp_alpha * (k[ix][iz]+kc)/(2*kc) - 1)));
            fil2 = 0.5 * (1 + cos(SF_PI * (2/lp_alpha * (k[ix][iz]+kc)/(2*kc) - 2/lp_alpha + 1)));

            filter[ix][iz] = fil1 * (k[ix][iz] >= -kc) * (k[ix][iz] < ((lp_alpha-1) * kc)) \
                           + 1    * (k[ix][iz] >= ((lp_alpha-1) * kc)) * (k[ix][iz] < ((1-lp_alpha) * kc)) \
                           + fil2 * (k[ix][iz] >= ((1-lp_alpha) * kc)) * (k[ix][iz] <= kc);
        }
    }
}