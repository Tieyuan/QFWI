/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  fd_ddz_pos.c: Finite difference operator to compute spatial derivative (d/dz) 
 *                with a positive shift on the staggered grid
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <omp.h>

void fd_ddz_pos(int nx, int nz, float **w, float **d)
/*< Finite difference operator to compute d/dz with a positive shift on the staggered grid >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx: number of grid points on the x-axis
     *      nz: number of grid points on the z-axis
     *      w:  original wavefield w
     *  Output
     *      d:  spatial derivative dw/dz
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float C1, C2;

    // Finite difference coefficients
    C1 = 9. / 8.;
    C2 = -1. / 24.;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 1; iz < (nz - 2); iz++) {         // interior
            d[ix][iz] = C1 * (w[ix][iz+1] - w[ix][iz]) + C2 * (w[ix][iz+2] - w[ix][iz-1]);
        }
    }

    #pragma omp parallel for private(ix)
    for (ix = 0; ix < nx; ix++) {
        d[ix][0] = w[ix][1] - w[ix][0];             // top margin
        d[ix][nz-2] = w[ix][nz-1] - w[ix][nz-2];    // bottom margin
        d[ix][nz-1] = d[ix][nz-2];                  // bottom margin
    }
}