/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  save_dLdmp.c: Compute dL/dm p from the buffer and save to disk
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/26/2020
--------------------------------------------------------------------------------*/

#include <fd.h>

void save_dLdmp(float ***buf3p, FILE *Fp_dLdcp, FILE *Fp_dLdgp)
/*< Compute dL/dm p from the buffer and save to disk >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      buf3p: 3-slice buffer for the wavefield snapshots
     *  Output
     *      Fp_dLdcp: pointer to the file for dL/dc p
     *      Fp_dLdgp: pointer to the file for dL/dg p
    ----------------------------------------------------------------------------*/

    extern int nx, nz, it;
    extern float **Ppc, **Ppg;
    int ix;

    if (it < 2)     return;     // Compute dL/dm p only when the 3-slice buffer is full

    // Compute dLdmp and write to disk files
    proc_dLdmp(buf3p, Ppc, Ppg);
    for (ix = 0; ix < nx; ix++)     fwrite(Ppc[ix], sizeof(float), nz, Fp_dLdcp);
    for (ix = 0; ix < nx; ix++)     fwrite(Ppg[ix], sizeof(float), nz, Fp_dLdgp);
}