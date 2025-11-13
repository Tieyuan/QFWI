/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inter_nu_H2.c: Wavefield interaction (nu, q and d^2L/dm^2 p)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/29/2020
--------------------------------------------------------------------------------*/

#include <stdbool.h>

void inter_nu_H2(float **nuc, float **nug, float **H2_cc, float **H2_cg, float **H2_gg, float **K_c, float **K_g)
/*< Wavefield interaction (nu, q and d^2L/dm^2 p) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nuc:   model space vector (velocity part)
     *      nug:   model space vector (attenuation part)
     *      H2_cc: H2 (velocity part)
     *      H2_cg: H2 (cross part)
     *      H2_gg: H2 (attenuation part)
     *  Output
     *      K_c:   interaction kernel (velocity part)
     *      K_g:   interaction kernel (attenuation part)
     * 
     *  Theory:
     *      K = - <nu, H2>_M
     *      H2 = <q, d^2L/dm^2 p>_U
    ----------------------------------------------------------------------------*/

    extern bool gnh;
    extern int pid, nx, nz;
    int ix, iz;

    if (gnh)    return;     // Not included this term in the Gauss-Newton Hessian

    if (pid == 0)   // Only apply on the Process 0
    {
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                K_c[ix][iz] += -nuc[ix][iz] * H2_cc[ix][iz];
                K_c[ix][iz] += -nug[ix][iz] * H2_cg[ix][iz];
                K_g[ix][iz] += -nuc[ix][iz] * H2_cg[ix][iz];
                K_g[ix][iz] += -nug[ix][iz] * H2_gg[ix][iz];
            }
        }
    }
}