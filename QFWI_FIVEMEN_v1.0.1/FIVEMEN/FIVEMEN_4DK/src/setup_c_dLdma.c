/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_c_dLdma.c: Set up the coefficients for (dL/dm)*
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/13/2020
--------------------------------------------------------------------------------*/

#include <rsf.h>

void setup_c_dLdma()
/*< Set up the coefficients for (dL/dm)* >*/
{
    extern int nx, nz, n_pml;
    extern float f0, c_d, g_d;
    extern float **c, **gam;
    extern float ***c_dLdma;

    int ix, iz;
    float w0;

    w0 = f0 * 2 * SF_PI;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            c_dLdma[ix][iz][0] = -2 / pow(c[ix][iz] + 1.0f, 3) * c_d;                        // (dL0 / dc)*
            c_dLdma[ix][iz][1] = gam[ix][iz] * w0 / pow(c[ix][iz] + 1.0f, 2) * c_d;          // (dL1 / dc)* (1st term)
            c_dLdma[ix][iz][2] = gam[ix][iz] / w0 * c_d;                              // (dL1 / dc)* (2nd term)
            c_dLdma[ix][iz][3] = SF_PI * gam[ix][iz] / pow(c[ix][iz] + 1.0f, 2) * c_d;       // (dL2 / dc)*
            c_dLdma[ix][iz][4] = -w0 / (c[ix][iz] + 1.0f) * g_d;                               // (dL1 / dgamma)* (1st term)
            c_dLdma[ix][iz][5] = c[ix][iz] / w0 * g_d;                                // (dL1 / dgamma)* (2nd term)
            c_dLdma[ix][iz][6] = -SF_PI / (c[ix][iz] + 1.0f) * g_d;                            // (dL2 / dgamma)* (1st term)
            c_dLdma[ix][iz][7] = -2 * SF_PI * gam[ix][iz] / w0 * g_d;                 // (dL2 / dgamma)* (2nd term)
        }
    }
}
