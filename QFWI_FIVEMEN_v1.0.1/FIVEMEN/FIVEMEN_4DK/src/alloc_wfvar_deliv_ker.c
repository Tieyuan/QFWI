/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  alloc_wfvar_deliv_ker.c: Memory allocation for wavefield state variables, adjoint sources 
 *                           and Frechet kernels
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/17/2022
--------------------------------------------------------------------------------*/
#include <rsf.h>

void alloc_wfvar_deliv_ker()
/*< Memory allocation for wavefield state variables, adjoint sources and Frechet kernels (ker) >*/
{
    extern bool snap;
    extern int nx, nz, nt, n_rec, nsdt, nt_snap;
    extern float *s_tr, *d_tr, *a_tr;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz,\
                 **d2pdt2, **Pp, \
                 **syn, **src_a, **src_a_p, **syn_p, \
                 **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g;
    extern float ***s_p, ***s_q, ***c_dLdm, ****s_ker;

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

    // Memory allocation for the synthetics, measurement, and adjoint sources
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
    g_c_bat = sf_floatalloc2(nz, nx);
    g_g_bat = sf_floatalloc2(nz, nx);
    g_c     = sf_floatalloc2(nz, nx);
    g_g     = sf_floatalloc2(nz, nx);

    // Memory allocation for the snapshots (forward, adjoint, and interaction)
    if (snap) {
        nt_snap = floor((nt - 1) / nsdt) + 1;
        s_ker = sf_floatalloc4(nz, nx, nt_snap, 4);
    }
}
