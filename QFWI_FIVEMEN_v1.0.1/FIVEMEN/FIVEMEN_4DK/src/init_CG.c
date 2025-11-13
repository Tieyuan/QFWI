/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  init_CG.c: Initialize the CG inner loop
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 03/02/2021
--------------------------------------------------------------------------------*/
#include <fd.h>
#include <mpi.h>
#include <math.h>

void init_CG()
/*< Initialize the CG inner loop >*/
{
    extern bool ilconverged, usesmo, usegmask;
    extern int nx, nz, n_pml, nrx_gf, nrz_gf, nrx_gf_g, nrz_gf_g;
    extern float cg_delta1;
    extern float eps1, eps2, s1PC, s2PC, depthsw;
    extern float **delta_c, **delta_g, **cg_r_c, **cg_r_g, **cg_y_c, **cg_y_g, **cg_p_c, **cg_p_g;
    extern float **g_c, **g_g, **h_c, **h_g, **gf, **gf_g;
    extern float ***PCil;

    float maxdhP, maxdhG;
    int ix, iz;

    ilconverged = false;
    
    // delta_m = 0
    init_ker(delta_c);
    init_ker(delta_g);

    // r = g
    init_ker(cg_r_c);
    update_array_2d(nx, nz, 1., cg_r_c, g_c, cg_r_c);
    init_ker(cg_r_g);
    update_array_2d(nx, nz, 1., cg_r_g, g_g, cg_r_g);
/*    
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            h_c[ix][iz] = sqrt(h_c[ix][iz]);
            h_g[ix][iz] = sqrt(h_g[ix][iz]);
        }
    }
*/
    maxabs2d(nx, nz, h_c, &maxdhP);
    maxabs2d(nx, nz, h_g, &maxdhG);
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            h_c[ix][iz] = h_c[ix][iz] + eps1 * maxdhP;
            h_g[ix][iz] = h_g[ix][iz] + eps2 * maxdhG;
        }
    }
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            h_c[ix][iz] = 1 / (h_c[ix][iz] * s1PC);
            h_g[ix][iz] = 1 / (h_g[ix][iz] * s2PC);
        }
    }
    wipe_sponge(nx, nz, n_pml, h_c, h_c);
    wipe_sponge(nx, nz, n_pml, h_g, h_g);
    if (usegmask) {                              
       mask_grad(h_c);
       mask_grad(h_g);
    }
    if (usesmo) {
       apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, h_c, h_c);
       apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf_g, h_g, h_g);
    }
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if ((ix >= n_pml) && (iz >= n_pml) && (ix < nx - n_pml) && (iz < nz - n_pml)) {
               PCil[0][ix][iz] = h_c[ix][iz] * pow((float)(iz - n_pml) / (float)(nz - 2 * n_pml - 1), depthsw);
               PCil[3][ix][iz] = h_g[ix][iz] * pow((float)(iz - n_pml) / (float)(nz - 2 * n_pml - 1), depthsw);
            } else {
               PCil[0][ix][iz] = 0.;
               PCil[3][ix][iz] = 0.;
            }
        }
    }
    
//    wipe_sponge(nx, nz, n_pml, h_c, h_c);
//    wipe_sponge(nx, nz, n_pml, h_g, h_g);
//    if (usegmask) {                              
//       mask_grad(h_c);
//       mask_grad(h_g);
//    }

    // y = P r
    precon2(nx, nz, cg_r_c, cg_r_g, PCil, cg_y_c, cg_y_g);
/*
    if (usesmo) {
       apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, cg_y_c, cg_y_c);
       apply_gf_smoothing(nrx_gf_g, nrz_gf_g, nx, nz, gf_g, cg_y_g, cg_y_g);
    }
    wipe_sponge(nx, nz, n_pml, cg_y_c, cg_y_c);
    wipe_sponge(nx, nz, n_pml, cg_y_g, cg_y_g);
    if (usegmask) {                              
       mask_grad(cg_y_c);
       mask_grad(cg_y_g);
    }
*/
    // p = -y
    init_ker(cg_p_c);
    update_array_2d(nx, nz, -1., cg_p_c, cg_y_c, cg_p_c);
    init_ker(cg_p_g);
    update_array_2d(nx, nz, -1., cg_p_g, cg_y_g, cg_p_g);

    // delta1 = r' * y
    mcorr(nx, nz, n_pml, cg_r_c, cg_r_g, cg_y_c, cg_y_g, &cg_delta1);
}
