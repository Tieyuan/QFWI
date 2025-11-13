/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  mask_grad.c: Apply mask on the gradient
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void mask_grad(float **K)
/*< Apply mask on the gradient >*/
{
    extern int nx, nz;
    extern float **gmask;

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            K[ix][iz] = gmask[ix][iz] * K[ix][iz];
        }
    }
}
