/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  alloc_wfvar_deliv_hbi_lm.c: Memory allocation for wavefield state variables, adjoint sources 
 *                              and Frechet kernels (Hessian-based inversion with limited memory)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/02/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <math.h>

void alloc_wfvar_deliv_hbi_lm()
/*< Memory allocation for wavefield state variables, adjoint sources and Frechet kernels (hbi_lm) >*/
{
    extern int nx, nz, nt, n_rec, n_batch, n_src, n_proc;
    extern float *s_tr, *d_tr, *a_tr, *stf_tr, *c_ls_src, *c_ls_bat, *c_ls;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz,\
                 **d2pdt2, **Pp, **Ppc, **Ppg, \
                 **syn, **synmu2, **src_a, **src_a_p, **src_2, **src_2_dfpdt, **src_2_p, **syn_p, \
                 **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g, \
                 **H2_cc_src, **H2_cg_src, **H2_gg_src, **H2_cc_bat, **H2_cg_bat, **H2_gg_bat, **H2_cc, **H2_cg, **H2_gg, \
                 **ds_pertc, **ds_pertg, **dz_pertc, **dz_pertg, **c_bak, **gam_bak, \
                 **delta_c, **delta_g, **cg_r_c, **cg_r_g, **cg_y_c, **cg_y_g, **cg_p_c, **cg_p_g, \
                 **xi_c_src, **xi_g_src, **xi_c_bat, **xi_g_bat, **xi_c, **xi_g;
    extern float **h_c_src, **h_g_src, **h_c_bat, **h_g_bat, **h_c, **h_g;
    extern float ***c_dLdm, ***c_dLdma, ***c_d2Ldm2, ***bufs, ***bufz, ***buf3p;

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
    Ppc    = sf_floatalloc2(nz, nx);
    Ppg    = sf_floatalloc2(nz, nx);

    // Memory allocation for the synthetics, measurement, and adjoint sources
    s_tr     = sf_floatalloc(nt);
    d_tr     = sf_floatalloc(nt);
    a_tr     = sf_floatalloc(nt);
    stf_tr   = sf_floatalloc(nt);
    syn      = sf_floatalloc2(n_rec, nt);
    syn_p      = sf_floatalloc2(n_rec, nt);
    synmu2   = sf_floatalloc2(n_rec, nt);
    src_a    = sf_floatalloc2(n_rec, nt);
    src_a_p  = sf_floatalloc2(n_rec, nt);
    src_2       = sf_floatalloc2(nz, nx);
    src_2_dfpdt = sf_floatalloc2(nz, nx);
    src_2_p     = sf_floatalloc2(nz, nx);

    // Memory allocation for the interaction coefficients
    c_dLdm   = sf_floatalloc3(8, nz, nx);
    c_dLdma  = sf_floatalloc3(8, nz, nx);
    c_d2Ldm2 = sf_floatalloc3(7, nz, nx);

    // Memory allocation for the Frechet kernels
    g_c_src = sf_floatalloc2(nz, nx);
    g_g_src = sf_floatalloc2(nz, nx);
    g_c_bat = sf_floatalloc2(nz, nx);
    g_g_bat = sf_floatalloc2(nz, nx);
    g_c     = sf_floatalloc2(nz, nx);
    g_g     = sf_floatalloc2(nz, nx);
    h_c_src = sf_floatalloc2(nz, nx);
    h_g_src = sf_floatalloc2(nz, nx);
    h_c_bat = sf_floatalloc2(nz, nx);
    h_g_bat = sf_floatalloc2(nz, nx);
    h_c     = sf_floatalloc2(nz, nx);
    h_g     = sf_floatalloc2(nz, nx);

    // Memory allocation for <q, d^2L/dm^2p> (H2)
    H2_cc_src = sf_floatalloc2(nz, nx);
    H2_cg_src = sf_floatalloc2(nz, nx);
    H2_gg_src = sf_floatalloc2(nz, nx);
    H2_cc_bat = sf_floatalloc2(nz, nx);
    H2_cg_bat = sf_floatalloc2(nz, nx);
    H2_gg_bat = sf_floatalloc2(nz, nx);
    H2_cc     = sf_floatalloc2(nz, nx);
    H2_cg     = sf_floatalloc2(nz, nx);
    H2_gg     = sf_floatalloc2(nz, nx);

    // Memory allocation of buffers for the synthetics, adjoint sources and wavefields
    n_batch = (ceil)((float)n_src / (float)n_proc);         // Number of batches
    bufs    = sf_floatalloc3(n_rec, nt, n_batch);
    bufz    = sf_floatalloc3(n_rec, nt, n_batch);
    buf3p   = sf_floatalloc3(nz, nx, 3);

    // Memory allocation for the line search
    c_ls_src = sf_floatalloc(6);
    c_ls_bat = sf_floatalloc(6);
    c_ls     = sf_floatalloc(6);
    ds_pertc = sf_floatalloc2(n_rec, nt);
    ds_pertg = sf_floatalloc2(n_rec, nt);
    dz_pertc = sf_floatalloc2(n_rec, nt);
    dz_pertg = sf_floatalloc2(n_rec, nt);
    c_bak    = sf_floatalloc2(nz, nx);
    gam_bak  = sf_floatalloc2(nz, nx);

    // Memory allocation for the inner loop variables
    delta_c = sf_floatalloc2(nz, nx);
    delta_g = sf_floatalloc2(nz, nx);
    cg_r_c = sf_floatalloc2(nz, nx);
    cg_r_g = sf_floatalloc2(nz, nx);
    cg_y_c = sf_floatalloc2(nz, nx);
    cg_y_g = sf_floatalloc2(nz, nx);
    cg_p_c = sf_floatalloc2(nz, nx);
    cg_p_g = sf_floatalloc2(nz, nx);
    xi_c_src = sf_floatalloc2(nz, nx);
    xi_g_src = sf_floatalloc2(nz, nx);
    xi_c_bat = sf_floatalloc2(nz, nx);
    xi_g_bat = sf_floatalloc2(nz, nx);
    xi_c = sf_floatalloc2(nz, nx);
    xi_g = sf_floatalloc2(nz, nx);
}
