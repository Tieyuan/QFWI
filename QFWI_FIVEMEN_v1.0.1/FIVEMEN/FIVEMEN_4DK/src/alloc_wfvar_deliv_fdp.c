/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  alloc_wfvar_deliv_fdp.c: Memory allocation for wavefield state variables, adjoint sources, 
 *                           Frechet kernels and Hessian-vector productes
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/13/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void alloc_wfvar_deliv_fdp()
/*< Memory allocation for wavefield state variables, adjoint sources and Frechet kernels (fdp) >*/
{
    extern int nx, nz, nt, n_rec;
    extern float *s_tr, *d_tr, *a_tr;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz,\
                 **d2pdt2, **Pp, \
                 **syn, **src_a, **src_a_p, **syn_p, \
                 **g_c_src, **g_g_src, **Hnu_c_src, **Hnu_g_src, **Hnu_c_bat, **Hnu_g_bat, **Hnu_c, **Hnu_g;
    extern float ***s_p, ***s_q, ***c_dLdm;

    // Memory allocation for the wavefield state variables
    ux_sgx = sf_floatalloc2(nz, nx);
    uz_sgz = sf_floatalloc2(nz, nx);
    rx     = sf_floatalloc2(nz, nx);
    rz     = sf_floatalloc2(nz, nx);
    p      = sf_floatalloc2(nz, nx);
    dp     = sf_floatalloc2(nz, nx);
    dux    = sf_floatalloc2(nz, nx);
    duz    = sf_floatalloc2(nz, nx);
    d2pdt2 = sf_floatalloc2(nz, nx);
    Pp     = sf_floatalloc2(nz, nx);

    // Memory allocation for the wavefield snapshots (forward and adjoint)
    s_p = sf_floatalloc3(nz, nx, nt);
    s_q = sf_floatalloc3(nz, nx, nt);

    // Memory allocation for the synthetics, measurement and adjoint sources
    s_tr    = sf_floatalloc(nt);
    d_tr    = sf_floatalloc(nt);
    a_tr    = sf_floatalloc(nt);
    syn     = sf_floatalloc2(n_rec, nt);
    syn_p     = sf_floatalloc2(n_rec, nt);
    src_a   = sf_floatalloc2(n_rec, nt);
    src_a_p = sf_floatalloc2(n_rec, nt);

    // Memory allocation for the interaction coefficients
    c_dLdm = sf_floatalloc3(8, nz, nx);

    // Memory allocation for the Frechet kernels
    g_c_src = sf_floatalloc2(nz, nx);
    g_g_src = sf_floatalloc2(nz, nx);

    // Memory allocation for the Hessian-vector product
    Hnu_c_src = sf_floatalloc2(nz, nx);
    Hnu_g_src = sf_floatalloc2(nz, nx);
    Hnu_c_bat = sf_floatalloc2(nz, nx);
    Hnu_g_bat = sf_floatalloc2(nz, nx);
    Hnu_c     = sf_floatalloc2(nz, nx);
    Hnu_g     = sf_floatalloc2(nz, nx);
}
