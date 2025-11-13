/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_kjar.c: Set up the Kjartansson model parameters (c and gamma)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_kjar(int nx, int nz, float f0, float f0_m, float **c0_m, float **Q, \
                float *c_max, float **c, float **gam)
/*< Set up the Kjartansson model parameters (c and gamma) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:    number of grid points on the x axis
     *      nz:    number of grid points on the z axis
     *      f0:    computing reference frequency
     *      f0_m:  model reference frequency
     *      c0_m:  phase velocity model at frequency f0_m
     *      Q:     quality factor Q model
     *  Output
     *      c_max: maximum velocity (c)
     *      c:     Kjartansson parameter c
     *      gam:   Kjartansson parameter gamma
    ----------------------------------------------------------------------------*/

    int ix, iz;
    *c_max = 0.;  // initialize the maximum velocity

    for (ix = 0; ix < nx; ix++){
        for (iz = 0; iz < nz; iz++){
            gam[ix][iz] = atan(1 / Q[ix][iz]) / SF_PI;
            c[ix][iz] = c0_m[ix][iz] * pow((f0 / f0_m), gam[ix][iz]) * cos(SF_PI * gam[ix][iz] / 2);
            if (c[ix][iz] > *c_max) {
                *c_max = c[ix][iz];
            }
        }
    }
}