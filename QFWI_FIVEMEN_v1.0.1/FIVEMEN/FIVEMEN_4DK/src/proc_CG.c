/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  proc_CG.c: Process and update variables at each CG iteration
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/02/2021
--------------------------------------------------------------------------------*/
#include <fd.h>
#include <mpi.h>

void proc_CG()
/*< Process and update variables at each CG iteration >*/
{
    extern bool ilconverged, usesmo, usegmask;
    extern int nx, nz, n_pml, iter_il;
    extern int nrx_gf, nrz_gf, nrx_gf_g, nrz_gf_g;
    extern float cg_delta0, cg_delta1;
    extern float **xi_c, **xi_g, **cg_p_c, **cg_p_g, **cg_r_c, **cg_r_g, **cg_y_c, **cg_y_g, **delta_c, **delta_g, **gf, **gf_g;
    extern float ***PCil;

    float p_xi, alpha, beta;


    // alpha = delta1 / (p' * xi)
    mcorr(nx, nz, n_pml, cg_p_c, cg_p_g, xi_c, xi_g, &p_xi);
    alpha = cg_delta1 / p_xi;

    // r = r + alpha * xi
    update_array_2d(nx, nz, alpha, cg_r_c, xi_c, cg_r_c);
    update_array_2d(nx, nz, alpha, cg_r_g, xi_g, cg_r_g);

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
    // delta0 = delta1
    cg_delta0 = cg_delta1;


    // delta1 = r' * y
    mcorr(nx, nz, n_pml, cg_r_c, cg_r_g, cg_y_c, cg_y_g, &cg_delta1);

    // GXTEST

    // // Call it converged if decrease is not big enough
    // if (cg_delta1 / cg_delta0 >= 0.9) {
    // // if (cg_delta0 < cg_delta1) {
    //     ilconverged = true;
    //     if (iter_il == 0) {
    //         copy_array_2d(nx, nz, cg_p_c, delta_c);
    //         copy_array_2d(nx, nz, cg_p_g, delta_g);
    //     }
    //     return;
    // }
    // GXTEST

    // delta_m = delta_m + alpha * p
    update_array_2d(nx, nz, alpha, delta_c, cg_p_c, delta_c);
    update_array_2d(nx, nz, alpha, delta_g, cg_p_g, delta_g);

    // beta = delta1 / delta0
    beta = cg_delta1 / cg_delta0;

    // p = -y + beta * p
    scale_array_2d(nx, nz, beta, cg_p_c, cg_p_c);
    scale_array_2d(nx, nz, beta, cg_p_g, cg_p_g);
    update_array_2d(nx, nz, -1., cg_p_c, cg_y_c, cg_p_c);
    update_array_2d(nx, nz, -1., cg_p_g, cg_y_g, cg_p_g);
}
