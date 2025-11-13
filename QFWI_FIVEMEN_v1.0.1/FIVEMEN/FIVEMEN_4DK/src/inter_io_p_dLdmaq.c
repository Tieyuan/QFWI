/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inter_io_p_dLdmaq.c: Wavefield interaction of p and (dL/dm)* q (loaded from the disk)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/28/2020
--------------------------------------------------------------------------------*/

#include <stdio.h>

void inter_io_p_dLdmaq(FILE *Fp_dLdcaq, FILE *Fp_dLdgaq, float **K_c, float **K_g)
/*< Wavefield interaction of p and (dL/dm)* q (loaded from the disk) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      Fp_dLdcaq: pointer to the file for (dL/dc)* q
     *      Fp_dLdgaq: pointer to the file for (dL/dg)* q
     *  Output
     *      K_c:   interaction kernel (velocity part)
     *      K_g:   interaction kernel (attenuation part)
    ----------------------------------------------------------------------------*/

    extern int nx, nz, nt, it;
    extern float dt;
    extern float **p, **Pp;
    int ix, iz;

    if ((it == 0) || (it == nt - 1))    return;     // No conducting interaction for the first and the last slice

    // Load (dL/dc)* q from disk
    fseek(Fp_dLdcaq, sizeof(float) * nx * nz * (nt - it - 2), SEEK_SET);    // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                           // Read (dL/dc)* q
        fread(Pp[ix], sizeof(float), nz, Fp_dLdcaq);
    }

    // Velocity (c) part interaction
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            K_c[ix][iz] += -Pp[ix][iz] * p[ix][iz] * dt;
        }
    }

    // Load (dL/dg)* q from disk
    fseek(Fp_dLdgaq, sizeof(float) * nx * nz * (nt - it - 2), SEEK_SET);    // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                           // Read (dL/dg)* q
        fread(Pp[ix], sizeof(float), nz, Fp_dLdgaq);
    }

    // Attenuation (gamma) part interaction
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            K_g[ix][iz] += -Pp[ix][iz] * p[ix][iz] * dt;
        }
    }
}