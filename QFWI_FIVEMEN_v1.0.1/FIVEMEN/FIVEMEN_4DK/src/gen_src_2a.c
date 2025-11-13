/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_2a.c: Generate the 2nd-order adjoint source
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/04/2020
--------------------------------------------------------------------------------*/

// #include <math.h>
#include <stdio.h>
#include <fd.h>

void gen_src_2a(float **nuc, float **nug)
/*< Generate the 2nd-order adjoint source >*/
{
    /*----------------------------------------------------------------------------
     *  L* mu1 = < mu2, d^2J/dp^2 >_U - < nu, (dL/dm)* q >_M
    ----------------------------------------------------------------------------*/

    extern bool verb, prog, gnh;
    extern int nx, nz, nt, pid, n_rec;
    extern float dt;
    extern float **c, **rho;
    extern float **synmu2;
    extern float ***src_2a, ***src_2a_p;

    // Zero initialization
    memset(src_2a[0][0], 0, nz * nx * nt * sizeof(float));
    memset(synmu2[0], 0, n_rec * nt * sizeof(float));
    if (pid == 0 && verb && prog)       print_action(5);

    // Part A of the source < mu2, d^2J/dp^2 >_U
    gen_src_2aA();

    // Second part of the source -< nu, (dL/dm)* q >_M
    if (!gnh)   gen_src_2aB(nuc, nug);

    // Convert to pressure source
    conv2psrc_wf(nx, nz, nt ,dt, c, rho, src_2a, src_2a_p);
}
