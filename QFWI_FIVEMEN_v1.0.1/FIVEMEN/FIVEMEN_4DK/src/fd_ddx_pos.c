/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  fd_ddx_pos.c: Finite difference operator to compute spatial derivative (d/dx) 
 *                with a positive shift on the staggered grid
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <omp.h>

void fd_ddx_pos(int nx, int nz, float **w, float **d)
/*< Finite difference operator to compute d/dx with a positive shift on the staggered grid >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx: number of grid points on the x-axis
     *      nz: number of grid points on the z-axis
     *      w:  original wavefield w
     *  Output
     *      d:  spatial derivative dw/dx
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float C1, C2;

    // Finite difference coefficients
    C1 = 9. / 8.;
    C2 = -1. / 24.;

    #pragma omp parallel for private(ix, iz)
    for (iz = 0; iz < nz; iz++){
        for (ix = 1; ix < (nx - 2); ix++) {         // interior
            d[ix][iz] = C1 * (w[ix+1][iz] - w[ix][iz]) + C2 * (w[ix+2][iz] - w[ix-1][iz]);
        }
    }

    #pragma omp parallel for private(iz)
    for (iz = 0; iz < nz; iz++){
        d[0][iz] = w[1][iz] - w[0][iz];             // left margin
        d[nx-2][iz] = w[nx-1][iz] - w[nx-2][iz];    // right margin
        d[nx-1][iz] = d[nx-2][iz];                  // right margin
    }
}