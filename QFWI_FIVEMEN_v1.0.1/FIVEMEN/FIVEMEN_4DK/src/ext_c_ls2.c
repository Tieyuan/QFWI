/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_c_ls2.c: Extract parameters for the 2 by 2 line search linear system (each source)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/09/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void ext_c_ls2(int i_batch)
/*< Extract parameters for the 2 by 2 line search linear system (each source) >*/
{
    /*----------------------------------------------------------------------------
     *  Theory
     *            c[0]                  c[1]                   c[2]
     *      < dz_c, du_c > * a_c + < dz_g, du_c > * a_g = - <z, du_c>
     *      < dz_c, du_g > * a_c + < dz_g, du_g > * a_g = - <z, du_g>
     *            c[3]                  c[4]                   c[5]
    ----------------------------------------------------------------------------*/
    extern bool upc, upg;
    extern int nt, n_rec;
    extern float *c_ls_src;
    extern float **ds_pertc, **ds_pertg, **dz_pertc, **dz_pertg;
    extern float ***bufz;

    int it, i_rec;

    for (it = 0; it < nt; it++) {
        for (i_rec = 0; i_rec < n_rec; i_rec++) {
            c_ls_src[0] += dz_pertc[it][i_rec] * ds_pertc[it][i_rec] * upc;
            c_ls_src[1] += dz_pertg[it][i_rec] * ds_pertc[it][i_rec] * upc * upg;
            c_ls_src[2] += -bufz[i_batch][nt - it - 1][i_rec] * ds_pertc[it][i_rec] * upc;
            c_ls_src[3] += dz_pertc[it][i_rec] * ds_pertg[it][i_rec] * upc * upg;
            c_ls_src[4] += dz_pertg[it][i_rec] * ds_pertg[it][i_rec] * upg;
            c_ls_src[5] += -bufz[i_batch][nt - it - 1][i_rec] * ds_pertg[it][i_rec] * upg;
        }
    }

}