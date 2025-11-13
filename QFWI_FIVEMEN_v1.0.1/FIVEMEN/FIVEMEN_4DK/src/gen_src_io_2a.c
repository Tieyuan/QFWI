/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_io_2a.c: Generate the 2nd-order adjoint source (with wavefields loaded from disk)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/28/2020
--------------------------------------------------------------------------------*/

#include <rsf.h>
#include <fftw3.h>
#include <fd.h>

void gen_src_io_2a(FILE *Fp_mu2, FILE *Fp_dLdcaq, FILE *Fp_dLdgaq, float **nuc, float **nug)
/*< Generate the 2nd-order adjoint source (with wavefields loaded from disk) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      Fp_mu2:    pointer to the file for mu2
     *      Fp_dLdcaq: pointer to the file for (dL/dc)* q
     *      Fp_dLdgaq: pointer to the file for (dL/dg)* q
     *      nuc:       velocity part of an arbitrary model space vector
     *      nug:       attenuation part of an arbitrary model space vector
     *  Output
     *      src_2_p:  pressure source of snapshot type (implicit)
     * 
     *  Theory
     *      L mu2 = - < nu, dL/dm p >_M
    ----------------------------------------------------------------------------*/

    extern bool gnh;
    extern int nx, nz, nt, it;
    extern float dt;
    extern float **src_2, **src_2_dfpdt, **src_2_p, **c, **rho;

    init_ker(src_2);                    // Zero initialization

    if (it == 0) {                      // Zero initialization at the first time slice for fp and dfp/dt
        init_ker(src_2_dfpdt);
        init_ker(src_2_p);
    }

    // Part A of the source < mu2, d^2J/dp^2 >_U
    gen_src_io_2aA(Fp_mu2);

    // Part B of the source -< nu, (dL/dm)* q >_M
    if (!gnh)   gen_src_io_2aB(Fp_dLdcaq, Fp_dLdgaq, nuc, nug);

    // Convert to pressure source
    conv2psrc_sn(nx, nz, nt, dt, c, rho, src_2, src_2_dfpdt, src_2_p);
}
