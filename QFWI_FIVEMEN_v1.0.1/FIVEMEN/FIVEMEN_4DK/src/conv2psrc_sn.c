/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  conv2psrc_sn.c: Convert to pressure source (snapshot sources)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/27/2020
--------------------------------------------------------------------------------*/

#include <math.h>

void conv2psrc_sn(int nx, int nz, int nt, float dt, float **c, float **rho, float **f, float **dfpdt, float **fp)
/*< Convert to pressure source (snapshot sources) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:    number of x-axis grid points
     *      nz:    number of z-axis grid points
     *      nt:    number of source time steps
     *      dt:    source time interval
     *      f:     original source (RHS of the wave equation)
     *  Output
     *      dfpdt: intermediate source (d fp / dt)
     *      fp:    pressure source
     * 
     *  Relation: f = 1 / c^2 * (d^2 fp / dt^2)
    ----------------------------------------------------------------------------*/

    int ix, iz;

    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            dfpdt[ix][iz] += f[ix][iz] * pow(c[ix][iz], 2) * rho[ix][iz] * dt;
            fp[ix][iz] += dfpdt[ix][iz] * dt;
        }
    }
}
