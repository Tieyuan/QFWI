/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_io_2f.c: Generate the 2nd-order forward source (with p loaded from disk)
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

void gen_src_io_2f(FILE *Fp_dLdcp, FILE *Fp_dLdgp, float **nuc, float **nug)
/*< Generate the 2nd-order forward source (with p loaded from disk) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      Fp_dLdcp: pointer to the file for dL/dc p
     *      Fp_dLdgp: pointer to the file for dL/dg p
     *      nuc:      velocity part of an arbitrary model space vector
     *      nug:      attenuation part of an arbitrary model space vector
     *  Output
     *      src_2_p:  pressure source of snapshot type (implicit)
     * 
     *  Theory
     *      L mu2 = - < nu, dL/dm p >_M
    ----------------------------------------------------------------------------*/

    extern int nx, nz, nt, it;
    extern float dt;
    extern float **Pp, **src_2, **src_2_dfpdt, **src_2_p, **c, **rho;
    int ix, iz;

    init_ker(src_2);                    // Zero initialization

    if (it == 0) {                      // Zero initialization at the first time slice for fp and dfp/dt
        init_ker(src_2_dfpdt);
        init_ker(src_2_p);
    }

    if (it > 1)
    {
        // Load dL/dc p from disk
        fseek(Fp_dLdcp, sizeof(float) * nx * nz * (it - 2), SEEK_SET);  // Move the pointer
        for (ix = 0; ix < nx; ix++) {                                   // Read dL/dc p
            fread(Pp[ix], sizeof(float), nz, Fp_dLdcp);
        }

        // Velocity (c) part interaction
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                src_2[ix][iz] += -Pp[ix][iz] * nuc[ix][iz];
            }
        }

        // Load dL/dc p from disk
        fseek(Fp_dLdgp, sizeof(float) * nx * nz * (it - 2), SEEK_SET);  // Move the pointer
        for (ix = 0; ix < nx; ix++) {                                   // Read dL/dg p
            fread(Pp[ix], sizeof(float), nz, Fp_dLdgp);
        }

        // Attenuation (gamma) part interaction
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                src_2[ix][iz] += -Pp[ix][iz] * nug[ix][iz];
            }
        }
    }

    // Convert to pressure source
    conv2psrc_sn(nx, nz, nt, dt, c, rho, src_2, src_2_dfpdt, src_2_p);
}
