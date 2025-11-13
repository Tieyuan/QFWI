/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  get_search_dir.c: Get search direction based on different optimization algorithms
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>
#include <math.h>

void get_search_dir(int iter)
/*< Get search direction based on different optimization algorithms >*/
{
    extern bool upc, upg, usesmo, usegmask, usehorf, usePC, useP4H, depthsw;
    extern int nx, nz, n_pml, i_opt, m_lbfgs, nrx_gf, nrz_gf, nrx_gf_g, nrz_gf_g;
    extern float opt_delta0, opt_delta1, c_d, g_d, eps1, eps2, s1PC, s2PC;
    extern float *opt_a, *opt_r;
    extern float **g_c, **g_g, **opt_y_c, **opt_y_g, **opt_p_c, **opt_p_g, **opt_g0_c, **opt_g0_g, \
                 **opt_dg_c, **opt_dg_g, **opt_dm_c, **opt_dm_g, **gf, **gf_g, **horfilter, **h_c, **h_g, **gf_g;
    extern float ***PC, ***opt_yy_c, ***opt_yy_g, ***opt_ss_c, ***opt_ss_g;

    int i, k, km, i_lbfgs;
    int ix, iz;
    float opt_delta1_c, opt_delta1_g, opt_deltam_c, opt_deltam_g, opt_deltam, opt_beta, \
          opt_ir, opt_gamma1, opt_gamma2, opt_gamma;
    float maxdhP, maxdhG;

    // Initialization
    if (iter == 0) {
        opt_delta1 = 1e10;
    }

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
       apply_gf_smoothing(nrx_gf_g, nrz_gf_g, nx, nz, gf_g, h_g, h_g);
    }

    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if ((ix >= n_pml) && (iz >= n_pml) && (ix < nx - n_pml) && (iz < nz - n_pml)) {
               PC[0][ix][iz] = h_c[ix][iz] * pow((float)(iz - n_pml) / (float)(nz - 2 * n_pml - 1), depthsw);
               PC[3][ix][iz] = h_g[ix][iz] * pow((float)(iz - n_pml) / (float)(nz - 2 * n_pml - 1), depthsw);
            } else {
               PC[0][ix][iz] = 0.;
               PC[3][ix][iz] = 0.;
            }
        }
    }

    // Smoothing search direction
    wipe_sponge(nx, nz, n_pml, g_c, g_c);
    wipe_sponge(nx, nz, n_pml, g_g, g_g);
    if (usegmask) {
        mask_grad(g_c);
        mask_grad(g_g);
    }
    if (usesmo) {
        if (upc)    apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, g_c, g_c);
        if (upg)    apply_gf_smoothing(nrx_gf_g, nrz_gf_g, nx, nz, gf_g, g_g, g_g);
    }
    if (usegmask) {
        mask_grad(g_c);
        mask_grad(g_g);
    }
    wipe_sponge(nx, nz, n_pml, g_c, g_c);
    wipe_sponge(nx, nz, n_pml, g_g, g_g);


    switch (i_opt) {
        /*   Preconditioned steepest descent (PSD)   */
        case 1:
            // y = P * g
            precon2(nx, nz, g_c, g_g, PC, opt_y_c, opt_y_g);
            // delta1 = g' * y
            mcorr1(nx, nz, n_pml, g_c, opt_y_c, &opt_delta1_c);
            mcorr1(nx, nz, n_pml, g_g, opt_y_g, &opt_delta1_g);
            opt_delta1 = opt_delta1_c * upc + opt_delta1_g * upg;
            // p = -y
            scale_array_2d(nx, nz, -1, opt_y_c, opt_p_c);
            scale_array_2d(nx, nz, -1, opt_y_g, opt_p_g);
            break;

        /*   Preconditioned conjugate gradient (PCG-FR)   */
        case 2:
            // delta0 = delta1
            opt_delta0 = opt_delta1;
            // y = P * g
            precon2(nx, nz, g_c, g_g, PC, opt_y_c, opt_y_g);
            // delta1 = g' * y
            mcorr1(nx, nz, n_pml, g_c, opt_y_c, &opt_delta1_c);
            mcorr1(nx, nz, n_pml, g_g, opt_y_g, &opt_delta1_g);
            opt_delta1 = opt_delta1_c * upc + opt_delta1_g * upg;
            if (iter == 0) {
                // p = -y
                scale_array_2d(nx, nz, -1, opt_y_c, opt_p_c);
                scale_array_2d(nx, nz, -1, opt_y_g, opt_p_g);
            } else {
                // beta = delta1 / delta0
                opt_beta = opt_delta1 / opt_delta0;
                // p = -y + beta * p
                scale_array_2d(nx, nz, opt_beta, opt_p_c, opt_p_c);
                scale_array_2d(nx, nz, opt_beta, opt_p_g, opt_p_g);
                update_array_2d(nx, nz, -1, opt_p_c, opt_y_c, opt_p_c);
                update_array_2d(nx, nz, -1, opt_p_g, opt_y_g, opt_p_g);
            }
            break;

        /*   Preconditioned conjugate gradient (PCG-PR)   */
        case 3:
            // delta0 = delta1
            opt_delta0 = opt_delta1;
            // deltam = g' * y
            if (iter > 0) {
                mcorr1(nx, nz, n_pml, g_c, opt_y_c, &opt_deltam_c);
                mcorr1(nx, nz, n_pml, g_g, opt_y_g, &opt_deltam_g);
                opt_deltam = opt_deltam_c * upc + opt_deltam_g * upg;
            }
            // y = P * g
            precon2(nx, nz, g_c, g_g, PC, opt_y_c, opt_y_g);
            // delta1 = g' * y
            mcorr1(nx, nz, n_pml, g_c, opt_y_c, &opt_delta1_c);
            mcorr1(nx, nz, n_pml, g_g, opt_y_g, &opt_delta1_g);
            opt_delta1 = opt_delta1_c * upc + opt_delta1_g * upg;
            if (iter == 0) {
                // p = -y
                scale_array_2d(nx, nz, -1, opt_y_c, opt_p_c);
                scale_array_2d(nx, nz, -1, opt_y_g, opt_p_g);
            } else {
                // beta = (delta1 - deltam) / delta0
                opt_beta = (opt_delta1 - opt_deltam) / opt_delta0;
		if (opt_beta < 0.) {
                   opt_beta = 0.;
		}
                // p = -y + beta * p
                scale_array_2d(nx, nz, opt_beta, opt_p_c, opt_p_c);
                scale_array_2d(nx, nz, opt_beta, opt_p_g, opt_p_g);
                update_array_2d(nx, nz, -1, opt_p_c, opt_y_c, opt_p_c);
                update_array_2d(nx, nz, -1, opt_p_g, opt_y_g, opt_p_g);
            }
            break;
        
        /*   L-BFGS   */
        case 4:

            if (iter == 0) {
                // p = -g
                scale_array_2d(nx, nz, -1, g_c, opt_p_c);
                scale_array_2d(nx, nz, -1, g_g, opt_p_g);

                // g0 = g
                copy_array_2d(nx, nz, g_c, opt_g0_c);
                copy_array_2d(nx, nz, g_g, opt_g0_g);

            } else {
                // dg = g - g0
                update_array_2d(nx, nz, -1, g_c, opt_g0_c, opt_dg_c);
                update_array_2d(nx, nz, -1, g_g, opt_g0_g, opt_dg_g);

                // g0 = g
                copy_array_2d(nx, nz, g_c, opt_g0_c);
                copy_array_2d(nx, nz, g_g, opt_g0_g);

                // size of the two loops
                if (iter < m_lbfgs) {
                    km = iter;
                } else {
                    km = m_lbfgs;
                }
                
                // Indexing
                k = iter;
                i_lbfgs = (iter - 1) % m_lbfgs;

                for (ix = 0; ix < nx; ix++) {
                    for (iz = 0; iz < nz; iz++) {
                        if (upc == false) {
                           opt_dm_c[ix][iz] = 0;
                           opt_dg_c[ix][iz] = 0;
	                }
                        if (upg == false) {
                           opt_dm_g[ix][iz] = 0;
                           opt_dg_g[ix][iz] = 0;
	                }
                    }
                }

                for (ix = 0; ix < nx; ix++) {
                    for (iz = 0; iz < nz; iz++) {
                        opt_dm_c[ix][iz] = opt_dm_c[ix][iz] / c_d;
                        opt_dm_g[ix][iz] = opt_dm_g[ix][iz] / g_d;
                    }
                }

                scale_array_2d(nx, nz, -1, g_c, opt_p_c);
                scale_array_2d(nx, nz, -1, g_g, opt_p_g);

                // Register s_k = x_{k+1} - x_k = dm, y_k = g_{k+1} - g_k = dg
                copy_array_2d(nx, nz, opt_dm_c, opt_ss_c[i_lbfgs]);
                copy_array_2d(nx, nz, opt_dm_g, opt_ss_g[i_lbfgs]);
                copy_array_2d(nx, nz, opt_dg_c, opt_yy_c[i_lbfgs]);
                copy_array_2d(nx, nz, opt_dg_g, opt_yy_g[i_lbfgs]);

                // gamma = (s_{k-1}' * y_{k-1}) / (y_{k-1}' * y{k-1})
                mcorr(nx, nz, n_pml, opt_ss_c[i_lbfgs], opt_ss_g[i_lbfgs], opt_yy_c[i_lbfgs], opt_yy_g[i_lbfgs], &opt_gamma1);
                mcorr(nx, nz, n_pml, opt_yy_c[i_lbfgs], opt_yy_g[i_lbfgs], opt_yy_c[i_lbfgs], opt_yy_g[i_lbfgs], &opt_gamma2);
                opt_gamma = opt_gamma1 / opt_gamma2;

                for (ix = 0; ix < nx; ix++) {
                    for (iz = 0; iz < nz; iz++) {
                        if (upc == false) {
                           g_c[ix][iz] = 0;
	                }
                        if (upg == false) {
                           g_g[ix][iz] = 0;
	                }
                    }
                }

                // q = g (use opt_y to represent q)
                copy_array_2d(nx, nz, g_c, opt_y_c);
                copy_array_2d(nx, nz, g_g, opt_y_g);


                // Loop 1 (TODO: QM)
                for (i = k - 1; i >= (k - km); i--) {
                    i_lbfgs = i % m_lbfgs;

                    // rho_k = 1 / (y_k' * s_k)
                    mcorr(nx, nz, n_pml, opt_yy_c[i_lbfgs], opt_yy_g[i_lbfgs], opt_ss_c[i_lbfgs], opt_ss_g[i_lbfgs], &opt_ir);
                    opt_r[i_lbfgs] = 1. / opt_ir;

                    // a_i = r_i * s_i' * q (use opt_y to represent q)
                    mcorr(nx, nz, n_pml, opt_ss_c[i_lbfgs], opt_ss_g[i_lbfgs], opt_y_c, opt_y_g, &opt_a[i_lbfgs]);
                    opt_a[i_lbfgs] = opt_a[i_lbfgs] * opt_r[i_lbfgs];

                    // q = q - a_i * y_i (use opt_y to represent q)
                    update_array_2d(nx, nz, -opt_a[i_lbfgs], opt_y_c, opt_yy_c[i_lbfgs], opt_y_c);
                    update_array_2d(nx, nz, -opt_a[i_lbfgs], opt_y_g, opt_yy_g[i_lbfgs], opt_y_g);
                }

//                if (useP4H) {
                    // Use multiparameter preconditioner as the initial guess for the inverse Hessian
                precon2(nx, nz, opt_y_c, opt_y_g, PC, opt_y_c, opt_y_g);

//                } else {
                    // q = gamma * q (use opt_y to represent q)
//                scale_array_2d(nx, nz, opt_gamma, opt_y_c, opt_y_c);
//                scale_array_2d(nx, nz, opt_gamma, opt_y_g, opt_y_g);
//                }

                // Loop 2
                for (i = k - km; i <= k - 1; i++) {
                    i_lbfgs = i % m_lbfgs;

                    // beta = r_i * y_i' * q (use opt_y to represent q)
                    mcorr(nx, nz, n_pml, opt_yy_c[i_lbfgs], opt_yy_g[i_lbfgs], opt_y_c, opt_y_g, &opt_beta);
                    opt_beta = opt_beta * opt_r[i_lbfgs];

                    // q = q + s_i * (a_i - beta) (use opt_y to represent q)
                    update_array_2d(nx, nz, opt_a[i_lbfgs] - opt_beta, opt_y_c, opt_ss_c[i_lbfgs], opt_y_c);
                    update_array_2d(nx, nz, opt_a[i_lbfgs] - opt_beta, opt_y_g, opt_ss_g[i_lbfgs], opt_y_g);
                }

                // p = -q (use opt_y to represent q)
                if (upc) scale_array_2d(nx, nz, -1., opt_y_c, opt_p_c);
                if (upg) scale_array_2d(nx, nz, -1., opt_y_g, opt_p_g);
            }
            break;
    }

    // Apply horizontal (k-domain low-pass) filter
    if (usehorf) {
        if (upc)    apply_kfilter(nx, nz, horfilter, opt_p_c, opt_p_c);
        if (upg)    apply_kfilter(nx, nz, horfilter, opt_p_g, opt_p_g);
    }

    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if (upc == false) {
               opt_p_c[ix][iz] = 0;
	    }
            if (upg == false) {
               opt_p_g[ix][iz] = 0;
	    }
        }
    }

}
