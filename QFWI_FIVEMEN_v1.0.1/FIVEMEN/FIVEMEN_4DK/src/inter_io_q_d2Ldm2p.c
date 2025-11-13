/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inter_io_q_d2Ldm2p.c: Wavefield interaction of q (current variable p) and d^L/dm^2 p (loaded from the disk)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/28/2020
--------------------------------------------------------------------------------*/

#include <stdio.h>

void inter_io_q_d2Ldm2p(FILE *Fp_d2Ldc2p, FILE *Fp_d2Ldcdgp, FILE *Fp_d2Ldg2p, float **H_cc, float **H_cg, float **H_gg)
/*< Wavefield interaction of q (current variable p) and d^L/dm^2 p (loaded from the disk) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      Fp_d2Ldc2p:  pointer to the file for d^2L/dc^2 p
     *      Fp_d2Ldcdgp: pointer to the file for d^2L/dcdg p
     *      Fp_d2Ldg2p:  pointer to the file for d^2L/dg^2 p
     *  Output
     *      H_cc:   interaction kernel (velocity part)
     *      H_cg:   interaction kernel (cross part)
     *      H_gg:   interaction kernel (attenuation part)
    ----------------------------------------------------------------------------*/

    extern int nx, nz, nt, it;
    extern float dt;
    extern float **p, **Pp;
    int ix, iz;

    if ((it == 0) || (it == nt - 1))    return;     // No conducting interaction for the first and the last slice

    // Load dL^2/dc^2 p from disk
    fseek(Fp_d2Ldc2p, sizeof(float) * nx * nz * (nt - it - 2), SEEK_SET);   // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                           // Read d^2L/dc^2 p
        fread(Pp[ix], sizeof(float), nz, Fp_d2Ldc2p);
    }

    // Velocity (c) part interaction <q, d^2L/dc^2 p>
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            H_cc[ix][iz] += Pp[ix][iz] * p[ix][iz] * dt;
        }
    }

    // Load d^2L/dcdg p from disk
    fseek(Fp_d2Ldcdgp, sizeof(float) * nx * nz * (nt - it - 2), SEEK_SET);  // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                           // Read d^2L/dc^2 p
        fread(Pp[ix], sizeof(float), nz, Fp_d2Ldcdgp);
    }

    // Cross part interaction <q, d^2L/dcdg p>
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            H_cg[ix][iz] += Pp[ix][iz] * p[ix][iz] * dt;
        }
    }

    // Load d^2L/dg^2 p from disk
    fseek(Fp_d2Ldg2p, sizeof(float) * nx * nz * (nt - it - 2), SEEK_SET);   // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                           // Read d^2L/dg^2 p
        fread(Pp[ix], sizeof(float), nz, Fp_d2Ldg2p);
    }

    // Attenuation (gamma) part interaction <q, d^2L/dg^2 p>
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            H_gg[ix][iz] += Pp[ix][iz] * p[ix][iz] * dt;
        }
    }
}