/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  scale_array_2d.c: Multiply a 2-D array with a scalar
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/10/2020
--------------------------------------------------------------------------------*/

#include <math.h>

void scale_array_2d(int nx, int nz, float c, float **m0, float **m)
/*< Multiply a 2-D array with a scalar >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx: number of x-axis grid points
     *      nz: number of z-axis grid points
     *      c:  step length
     *      m0: original array
     *  Output
     *      m:  scaled array
     * 
     *  Relation: m = m0 * c
    ----------------------------------------------------------------------------*/

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            m[ix][iz] = m0[ix][iz] * c;
        }
    }
}