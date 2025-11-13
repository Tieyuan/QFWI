/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  save_d2Ldm2p.c: Compute d^2L/dm^2 p from the buffer and save to disk
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/28/2020
--------------------------------------------------------------------------------*/

#include <fd.h>

void save_d2Ldm2p(float ***buf3p, FILE *Fp_d2Ldc2p, FILE *Fp_d2Ldcdgp, FILE *Fp_d2Ldg2p)
/*< Compute d^2L/dm^2 p from the buffer and save to disk >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      buf3p: 3-slice buffer for the wavefield snapshots
     *  Output
     *      Fp_d2Ldc2p:  pointer to the file for d^2L/dc^2 p
     *      Fp_d2Ldcdgp: pointer to the file for d^2L/dgdc p
     *      Fp_d2Ldg2p:  pointer to the file for d^2L/dg^2 p
    ----------------------------------------------------------------------------*/

    extern int nx, nz, it;
    extern float **Ppc, **Ppg, **Pp;
    int ix;

    if (it < 2)     return;     // Compute dL/dm p only when the 3-slice buffer is full

    // Compute dLdmp and write to disk files
    proc_d2Ldm2p(buf3p, Ppc, Pp, Ppg);
    for (ix = 0; ix < nx; ix++)     fwrite(Ppc[ix], sizeof(float), nz, Fp_d2Ldc2p);
    for (ix = 0; ix < nx; ix++)     fwrite(Pp[ix],  sizeof(float), nz, Fp_d2Ldcdgp);
    for (ix = 0; ix < nx; ix++)     fwrite(Ppg[ix], sizeof(float), nz, Fp_d2Ldg2p);
}