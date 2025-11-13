/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inter_io_q_dLdmp.c: Wavefield interaction of q (current variable p) and dL/dm p (loaded from the disk)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/29/2020
--------------------------------------------------------------------------------*/

#include <stdio.h>

void inter_io_q_dLdmp(FILE *Fp_dLdcp, FILE *Fp_dLdgp, float **K_c, float **K_g)
/*< Wavefield interaction of q (current variable p) and dL/dm p (loaded from the disk) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      Fp_dLdcp: pointer to the file for dL/dc p
     *      Fp_dLdgp: pointer to the file for dL/dg p
     *  Output
     *      K_c:   interaction kernel (velocity part)
     *      K_g:   interaction kernel (attenuation part)
    ----------------------------------------------------------------------------*/

    extern int nx, nz, nt, it;
    extern float dt;
    extern float **p, **Pp;
    int ix, iz;

    if ((it == 0) || (it == nt - 1))    return;     // No conducting interaction for the first and the last slice

    // Load dL/dc p from disk
    fseek(Fp_dLdcp, sizeof(float) * nx * nz * (nt - it - 2), SEEK_SET);     // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                           // Read dL/dc p
        fread(Pp[ix], sizeof(float), nz, Fp_dLdcp);
    }

    // Velocity (c) part interaction
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            K_c[ix][iz] += -Pp[ix][iz] * p[ix][iz] * dt;
        }
    }

    // Load dL/dg p from disk
    fseek(Fp_dLdgp, sizeof(float) * nx * nz * (nt - it - 2), SEEK_SET);     // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                           // Read dL/dg p
        fread(Pp[ix], sizeof(float), nz, Fp_dLdgp);
    }

    // Attenuation (gamma) part interaction
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            K_g[ix][iz] += -Pp[ix][iz] * p[ix][iz] * dt;
        }
    }
}