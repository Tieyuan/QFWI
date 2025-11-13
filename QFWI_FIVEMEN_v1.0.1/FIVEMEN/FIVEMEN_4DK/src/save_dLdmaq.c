/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  save_dLdmaq.c: Compute (dL/dm)* q from the buffer and save to disk
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/27/2020
--------------------------------------------------------------------------------*/

#include <fd.h>

void save_dLdmaq(float ***buf3p, FILE *Fp_dLdcaq, FILE *Fp_dLdgaq)
/*< Compute (dL/dm)* q from the buffer and save to disk >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      buf3p: 3-slice buffer for the wavefield snapshots
     *  Output
     *      Fp_dLdcaq: pointer to the file for (dL/dc)* q
     *      Fp_dLdgaq: pointer to the file for (dL/dg)* q
    ----------------------------------------------------------------------------*/

    extern int nx, nz, it;
    extern float **Ppc, **Ppg;
    int ix;

    if (it < 2)     return;     // Compute dL/dm p only when the 3-slice buffer is full

    // Compute dLdmp and write to disk files
    proc_dLdmaq(buf3p, Ppc, Ppg);
    for (ix = 0; ix < nx; ix++)     fwrite(Ppc[ix], sizeof(float), nz, Fp_dLdcaq);
    for (ix = 0; ix < nx; ix++)     fwrite(Ppg[ix], sizeof(float), nz, Fp_dLdgaq);
}