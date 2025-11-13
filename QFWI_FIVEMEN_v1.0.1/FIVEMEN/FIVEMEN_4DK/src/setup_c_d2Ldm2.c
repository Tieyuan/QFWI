/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_c_d2Ldm2.c: Set up the coefficients for d^2L/dm^2
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/13/2020
--------------------------------------------------------------------------------*/

#include <rsf.h>

void setup_c_d2Ldm2()
/*< Set up the coefficients for d^2L/dm^2 >*/
{
    extern int nx, nz, n_pml;
    extern float f0, c_d, g_d;
    extern float **c, **gam;
    extern float ***c_d2Ldm2;

    int ix, iz;
    float w0;

    w0 = f0 * 2 * SF_PI;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            c_d2Ldm2[ix][iz][0] = 6 / pow(c[ix][iz] + 1.0f, 4) * c_d * c_d;                            // d^2L0 / dc^2
            c_d2Ldm2[ix][iz][1] = -2 * w0 * gam[ix][iz] / pow(c[ix][iz] + 1.0f, 3) * c_d * c_d;        // d^2L1 / dc^2
            c_d2Ldm2[ix][iz][2] = 2 * SF_PI * gam[ix][iz] / pow(c[ix][iz] + 1.0f, 3) * c_d * c_d;      // d^2L2 / dc^2
            c_d2Ldm2[ix][iz][3] = w0 / pow(c[ix][iz] + 1.0f, 2) * c_d * g_d;                           // d^2L1 / dc dgamma (1st term)
            c_d2Ldm2[ix][iz][4] = 1 / w0 * c_d * g_d;                                           // d^2L1 / dc dgamma (2nd term)
            c_d2Ldm2[ix][iz][5] = -SF_PI / pow(c[ix][iz] + 1.0f, 2) * c_d * g_d;                       // d^2L2 / dc dgamma
            c_d2Ldm2[ix][iz][6] = 2 * SF_PI / w0 * g_d * g_d;                                   // d^2L2 / dgamma^2
        }
    }
}
