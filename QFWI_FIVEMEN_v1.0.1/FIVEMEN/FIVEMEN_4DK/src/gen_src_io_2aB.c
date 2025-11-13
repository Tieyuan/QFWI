/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_io_2aB.c: Generate part B of the 2nd-order adjoint source (with q loaded from disk)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/29/2020
--------------------------------------------------------------------------------*/

#include <rsf.h>
#include <fftw3.h>
#include <fd.h>

void gen_src_io_2aB(FILE *Fp_dLdcaq, FILE *Fp_dLdgaq, float **nuc, float **nug)
/*< Generate part B of the 2nd-order adjoint source (with q loaded from disk) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      Fp_dLdcaq: pointer to the file for (dL/dc)* q
     *      Fp_dLdgaq: pointer to the file for (dL/dg)* q
     *      nuc:       velocity part of an arbitrary model space vector
     *      nug:       attenuation part of an arbitrary model space vector
     * 
     *  Theory
     *      L* mu1 = - < nu, (dL/dm)* q >_M
    ----------------------------------------------------------------------------*/

    extern int nx, nz, it;
    extern float **Pp, **src_2;
    int ix, iz;

    if (it > 1)
    {
        // Load (dL/dc)* q from disk
        fseek(Fp_dLdcaq, sizeof(float) * nx * nz * (it - 2), SEEK_SET);     // Move the pointer
        for (ix = 0; ix < nx; ix++) {                                       // Read (dL/dc)* q
            fread(Pp[ix], sizeof(float), nz, Fp_dLdcaq);
        }

        // Velocity (c) part interaction
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                src_2[ix][iz] += -Pp[ix][iz] * nuc[ix][iz];
            }
        }

        // Load (dL/dg)* q from disk
        fseek(Fp_dLdgaq, sizeof(float) * nx * nz * (it - 2), SEEK_SET);     // Move the pointer
        for (ix = 0; ix < nx; ix++) {                                       // Read (dL/dg)* q
            fread(Pp[ix], sizeof(float), nz, Fp_dLdgaq);
        }

        // Attenuation (gamma) part interaction
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                src_2[ix][iz] += -Pp[ix][iz] * nug[ix][iz];
            }
        }
    }
}