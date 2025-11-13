/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  alloc_wfvar_deliv_for.c: Memory allocation for wavefield state variables 
 *                           and deliverables for the forward simulation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void alloc_wfvar_deliv_for()
/*< Memory allocation for wavefield state variables and deliverables (for) >*/
{
    extern bool snap;
    extern int nx, nz, nt, n_rec, nsdt, nt_snap;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz, **syn, **syn_p, ***s_p;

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
    if (snap) {
        nt_snap = floor((nt - 1) / nsdt) + 1;
        s_p = sf_floatalloc3(nz, nx, nt_snap);
    }
}
