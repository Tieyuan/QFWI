/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_born.c: Extract Born modeling synthetics
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/15/2020
--------------------------------------------------------------------------------*/

void ext_born(int i_batch, float **ds_pert, float **dz_pert)
/*< Extract Born modeling synthetics >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      i_batch: batch index
     *  Output
     *      ds_pert: synthetic residual (Born modeling synthetic)
     *      dz_pert: adjoint source residual (w/o time reversal)
    ----------------------------------------------------------------------------*/

    extern int nt, n_rec;
    extern float **syn, **src_a;
    extern float ***bufs, ***bufz;

    int it, i_rec;

    #pragma omp parallel for private(it, i_rec)
    for (it = 0; it < nt; it++) {
        for (i_rec = 0; i_rec < n_rec; i_rec++) {
            ds_pert[it][i_rec] = syn[it][i_rec] - bufs[i_batch][it][i_rec];
            dz_pert[it][i_rec] = src_a[nt - it - 1][i_rec] - bufz[i_batch][nt - it - 1][i_rec];
        }
    }

}
