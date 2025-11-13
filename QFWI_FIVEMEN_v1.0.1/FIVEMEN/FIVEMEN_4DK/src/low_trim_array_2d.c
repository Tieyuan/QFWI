/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  low_trim_array_2d.c: Low-trim a 2-D array
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/09/2020
--------------------------------------------------------------------------------*/

void low_trim_array_2d(int nx, int nz, int n_pml, float thres, float **m)
/*< Low-trim a 2-D array >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:    number of x-axis grid points
     *      nz:    number of z-axis grid points
     *      thres: low-end threshold
     *      m:     original 2-D array
     *  Output
     *      m:     low-trimmed 2-D array
    ----------------------------------------------------------------------------*/

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if (m[ix][iz] < thres)  m[ix][iz] = thres;
        }
    }
}
