/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  rotate_s_lbfgs.c: Rotate the s vectors (model update) in the L-BFGS method
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/02/2021
--------------------------------------------------------------------------------*/
#include <fd.h>

void rotate_s_lbfgs(int iter)
/*< Rotate the s vectors (model update) in the L-BFGS method >*/
{
    extern int nx, nz, i_opt, m_lbfgs, opt_j, n_pml;
    extern float **c, **gam, **c_bak, **gam_bak;
    extern float ***opt_ss_c, ***opt_ss_g;

    int i;
    
    if (i_opt == 4) {
        if (iter + 1 > m_lbfgs) {
            for (i = 0; i < (m_lbfgs - 1); i++) {
                copy_array_2d(nx, nz, opt_ss_c[i + 1], opt_ss_c[i]);
                copy_array_2d(nx, nz, opt_ss_g[i + 1], opt_ss_g[i]);
            }
            // register the new s_j
            update_array_2d(nx, nz, -1, c,   c_bak,    opt_ss_c[opt_j - 1]);
            update_array_2d(nx, nz, -1, gam, gam_bak,  opt_ss_g[opt_j - 1]);
            wipe_sponge(nx, nz, n_pml, opt_ss_c[opt_j - 1], opt_ss_c[opt_j - 1]);
            wipe_sponge(nx, nz, n_pml, opt_ss_g[opt_j - 1], opt_ss_g[opt_j - 1]);
        } else {
            // register the new s_j
            update_array_2d(nx, nz, -1, c,   c_bak,    opt_ss_c[opt_j]);
            update_array_2d(nx, nz, -1, gam, gam_bak,  opt_ss_g[opt_j]);
            wipe_sponge(nx, nz, n_pml, opt_ss_c[opt_j], opt_ss_c[opt_j]);
            wipe_sponge(nx, nz, n_pml, opt_ss_g[opt_j], opt_ss_g[opt_j]);
        }
    }
}