/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  alloc_wfvar_deliv_rtm.c: Memory allocation for wavefield state variables, adjoint sources 
 *                           and migration images (rtm)
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>

void alloc_wfvar_deliv_rtm()
/*< Memory allocation for wavefield state variables, adjoint sources and migration images (rtm) >*/
{
    extern int nx, nz, nt, n_rec;
    extern float *s_tr, *d_tr, *a_tr;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz,\
                 **src_a, **src_a_p, **img_src, **img_bat, **img;
    extern float ***s_p, ***s_q;

    // Memory allocation for the wavefield state variables
    ux_sgx = sf_floatalloc2(nz, nx);
    uz_sgz = sf_floatalloc2(nz, nx);
    rx     = sf_floatalloc2(nz, nx);
    rz     = sf_floatalloc2(nz, nx);
    p      = sf_floatalloc2(nz, nx);
    dp     = sf_floatalloc2(nz, nx);
    dux    = sf_floatalloc2(nz, nx);
    duz    = sf_floatalloc2(nz, nx);

    // Memory allocation for the wavefield snapshots (forward and adjoint)
    s_p = sf_floatalloc3(nz, nx, nt);
    s_q = sf_floatalloc3(nz, nx, nt);

    // Memory allocation for the synthetics, measurement, and adjoint sources
    s_tr    = sf_floatalloc(nt);
    d_tr    = sf_floatalloc(nt);
    a_tr    = sf_floatalloc(nt);
    src_a   = sf_floatalloc2(n_rec, nt);
    src_a_p = sf_floatalloc2(n_rec, nt);

    // Memory allocation for the migration images
    img_src = sf_floatalloc2(nz, nx);
    img_bat = sf_floatalloc2(nz, nx);
    img     = sf_floatalloc2(nz, nx);
}
