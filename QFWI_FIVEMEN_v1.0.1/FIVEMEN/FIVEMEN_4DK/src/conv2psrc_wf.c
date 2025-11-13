/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  conv2psrc_wf.c: Convert to pressure source (wavefield sources)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/04/2020
--------------------------------------------------------------------------------*/

#include <math.h>

void conv2psrc_wf(int nx, int nz, int nt, float dt, float **c, float **rho, float ***f, float ***fp)
/*< Convert to pressure source (wavefield sources) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:     number of x-axis grid points
     *      nz:     number of z-axis grid points
     *      nt:     number of source time steps
     *      dt:     source time interval
     *      f:      original source (RHS of the wave equation)
     *  Output
     *      fp:     pressure source
     * 
     *  Relation: f = 1 / c^2 * (d^2 fp / dt^2)
    ----------------------------------------------------------------------------*/

    int ix, iz, it;
    float dfpdt;

    // Zero initialization
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            fp[0][ix][iz] = 0;
        }
    }

    #pragma omp parallel for private(ix, iz, it, dfpdt)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            dfpdt = 0;
            for (it = 0; it < nt - 1; it++) {
                dfpdt += f[it][ix][iz] * pow(c[ix][iz], 2) * rho[ix][iz] * dt;
                fp[it + 1][ix][iz] = fp[it][ix][iz] + dfpdt * dt;
            }
        }
    }
}
