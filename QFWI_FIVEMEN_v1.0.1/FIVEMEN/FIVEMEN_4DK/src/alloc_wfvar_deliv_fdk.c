/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  alloc_wfvar_deliv_fdk.c: Memory allocation for wavefield state variables 
 *                           and deliverables for the finite-difference Frechet kernel
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/06/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void alloc_wfvar_deliv_fdk()
/*< Memory allocation for wavefield state variables and deliverables (fdk) >*/
{
    extern int nx, nz, nt, n_rec, n_proc;
    extern float *gather_buffer;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz, **syn, **g_c, **g_g, **syn_p;

    // Memory allocation for the wavefield state variables
    ux_sgx = sf_floatalloc2(nz, nx);
    uz_sgz = sf_floatalloc2(nz, nx);
    rx     = sf_floatalloc2(nz, nx);
    rz     = sf_floatalloc2(nz, nx);
    p      = sf_floatalloc2(nz, nx);
    dp     = sf_floatalloc2(nz, nx);
    dux    = sf_floatalloc2(nz, nx);
    duz    = sf_floatalloc2(nz, nx);

    // Memory allocation for the deliverables
    syn = sf_floatalloc2(n_rec, nt);
    syn_p = sf_floatalloc2(n_rec, nt);

    // Memory allocation for the Frechet kernels
    gather_buffer = sf_floatalloc(n_proc);
    g_c = sf_floatalloc2(nz, nx);
    g_g = sf_floatalloc2(nz, nx);
}
