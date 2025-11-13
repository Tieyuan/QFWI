/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_visco.c: Set up the fractional viscoacoustic wave equation parameters (beta)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_visco(int nx, int nz, float f0, float **c, float **gam, float ***beta)
/*< Set up the fractional viscoacoustic wave equation parameters (beta) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:   number of grid points on the x axis
     *      nz:   number of grid points on the z axis
     *      f0:   computing reference frequency
     *      c:    Kjartansson parameter c
     *      gam:  Kjartansson parameter gamma
     *  Output
     *      beta: fractional viscoacoustic wave equation parameters
     * 
     *  Reference:
     *      Xing, G., & Zhu, T. (2019). Modeling frequency‐independent Q 
     *      viscoacoustic wave propagation in heterogeneous media. 
     *      Journal of Geophysical Research: Solid Earth.
     *      Equation (7)
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float w0;

    w0 = f0 * 2 * SF_PI;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            beta[ix][iz][0] = -gam[ix][iz] * c[ix][iz] * w0;
            beta[ix][iz][1] = pow(c[ix][iz], 2);
            beta[ix][iz][2] = gam[ix][iz] * pow(c[ix][iz], 3) / w0;
            beta[ix][iz][3] = SF_PI * gam[ix][iz] * c[ix][iz];
            beta[ix][iz][4] = SF_PI * pow(gam[ix][iz], 2) * pow(c[ix][iz], 2) / w0;
        }
    }
}