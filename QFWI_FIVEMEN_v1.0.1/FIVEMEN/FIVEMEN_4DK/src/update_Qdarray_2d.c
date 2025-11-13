/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  update_array_2d.c: Update a 2-D array along a direction with a step length
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/07/2020
--------------------------------------------------------------------------------*/

#include <math.h>
#include <rsf.h>

void update_Qdarray_2d(int nx, int nz, float c, float **m0, float **d, float **m)
/*< Update a 2-D array along a direction with a step length >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx: number of x-axis grid points
     *      nz: number of z-axis grid points
     *      c:  step length
     *      m0: original array
     *      d:  update direction
     *  Output
     *      m:  updated array
     * 
     *  Relation: m = m0 + c * d
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float gamQ1, gamQ2;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
	    gamQ1 = 1 / tan(m0[ix][iz] * SF_PI);
	    gamQ2 = 1 / tan(d[ix][iz] * SF_PI);
            m[ix][iz] = gamQ1 + c * gamQ2;
        }
    }
}
