/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  alloc_wfvar_deliv_gbi.c: Memory allocation for wavefield state variables, adjoint sources 
 *                           and Frechet kernels (gradient-based inversion)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/13/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <math.h>

void alloc_wfvar_deliv_gbi()
/*< Memory allocation for wavefield state variables, adjoint sources and Frechet kernels (gbi) >*/
{
    extern int nx, nz, nt, n_rec, n_batch, n_src, n_proc, i_opt, m_lbfgs, nJ;
    extern float *s_tr, *d_tr, *a_tr, *stf_tr, *c_ls_src, *c_ls_bat, *c_ls, *opt_r, *opt_a, *Jlist;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz,\
                 **d2pdt2, **Pp, \
                 **syn, **src_a, **src_a_p, **syn_p, \
                 **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g, \
                 **ds_pertc, **ds_pertg, **dz_pertc, **dz_pertg, **c_bak, **gam_bak, \
                 **opt_p_c, **opt_p_g, **opt_y_c, **opt_y_g, **opt_g0_c, **opt_g0_g, **opt_q_c, **opt_q_g, \
                 **opt_dg_c, **opt_dg_g, **opt_dm_c, **opt_dm_g;
    extern float **h_c_src, **h_g_src, **h_c_bat, **h_g_bat, **h_c, **h_g;
    extern float ***s_p, ***s_q, ***c_dLdm, ***bufs, ***bufz, ***opt_ss_c, ***opt_ss_g, ***opt_yy_c, ***opt_yy_g;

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
    stf_tr  = sf_floatalloc(nt);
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
    h_c_src = sf_floatalloc2(nz, nx);
    h_g_src = sf_floatalloc2(nz, nx);
    h_c_bat = sf_floatalloc2(nz, nx);
    h_g_bat = sf_floatalloc2(nz, nx);
    h_c     = sf_floatalloc2(nz, nx);
    h_g     = sf_floatalloc2(nz, nx);

    // Memory allocation for the optimization
    opt_y_c = sf_floatalloc2(nz, nx);
    opt_y_g = sf_floatalloc2(nz, nx);
    opt_p_c = sf_floatalloc2(nz, nx);
    opt_p_g = sf_floatalloc2(nz, nx);

    // GXNL
    if (i_opt == 4) {   // Special allocation for the L-BFGS
        opt_r = sf_floatalloc(m_lbfgs);
        opt_a = sf_floatalloc(m_lbfgs);
        opt_g0_c = sf_floatalloc2(nz, nx);
        opt_g0_g = sf_floatalloc2(nz, nx);
        opt_dm_c = sf_floatalloc2(nz, nx);
        opt_dm_g = sf_floatalloc2(nz, nx);
        opt_dg_c = sf_floatalloc2(nz, nx);
        opt_dg_g = sf_floatalloc2(nz, nx);
        opt_q_c  = sf_floatalloc2(nz, nx);
        opt_q_g  = sf_floatalloc2(nz, nx);
        opt_ss_c = sf_floatalloc3(nz, nx, m_lbfgs);
        opt_ss_g = sf_floatalloc3(nz, nx, m_lbfgs);
        opt_yy_c = sf_floatalloc3(nz, nx, m_lbfgs);
        opt_yy_g = sf_floatalloc3(nz, nx, m_lbfgs);
    }
    // GXNL

    // GXNL
    // if (i_opt == 4) {   // Special allocation for the L-BFGS
    //     opt_r = sf_floatalloc(m_lbfgs);
    //     opt_a = sf_floatalloc(m_lbfgs);
    //     opt_g0_c = sf_floatalloc2(nz, nx);
    //     opt_g0_g = sf_floatalloc2(nz, nx);
    //     opt_q_c = sf_floatalloc2(nz, nx);
    //     opt_q_g = sf_floatalloc2(nz, nx);
    //     opt_ss_c = sf_floatalloc3(nz, nx, m_lbfgs);
    //     opt_ss_g = sf_floatalloc3(nz, nx, m_lbfgs);
    //     opt_yy_c = sf_floatalloc3(nz, nx, m_lbfgs);
    //     opt_yy_g = sf_floatalloc3(nz, nx, m_lbfgs);
    //     memset(opt_ss_c[0][0], 0, nz * nx * sizeof(float));
    //     memset(opt_ss_g[0][0], 0, nz * nx * sizeof(float));
    //     memset(opt_yy_c[0][0], 0, nz * nx * sizeof(float));
    //     memset(opt_yy_g[0][0], 0, nz * nx * sizeof(float));
    // }
    // GXNL
    
    // Memory allocation for the synthetic buffers and the adjoint source buffers
    n_batch = (ceil)((float)n_src / (float)n_proc);         // Number of batches
    bufs    = sf_floatalloc3(n_rec, nt, n_batch);
    bufz    = sf_floatalloc3(n_rec, nt, n_batch);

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

    // Memory allocation for the convergence determination
    Jlist = sf_floatalloc(nJ);
}
