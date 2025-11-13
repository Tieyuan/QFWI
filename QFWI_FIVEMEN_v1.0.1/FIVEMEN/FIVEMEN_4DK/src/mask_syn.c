/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  mask_syn.c: Apply mask on the synthetic
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/02/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void mask_syn()
/*< Apply mask on the synthetic >*/
{
    extern bool usedmask;
    extern int n_rec, nt, i_src;
    extern float **syn;
    extern float ***dmask;

    int i_rec, it;

    if (usedmask) {
        for (it = 0; it < nt; it++) {
            for (i_rec = 0; i_rec < n_rec; i_rec++) {
                syn[it][i_rec] = syn[it][i_rec] * dmask[i_src][it][i_rec];
            }
        }
    }
}