/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  copy_array_2d.c: Copy a 2-D array
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/09/2020
--------------------------------------------------------------------------------*/

void copy_array_2d(int nx, int nz, float **m1, float **m2)
/*< Copy a 2-D array >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx: number of x-axis grid points
     *      nz: number of z-axis grid points
     *      m1: original array
     *  Output
     *      m2: new array (a copy of m1)
    ----------------------------------------------------------------------------*/

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            m2[ix][iz] = m1[ix][iz];
        }
    }
}