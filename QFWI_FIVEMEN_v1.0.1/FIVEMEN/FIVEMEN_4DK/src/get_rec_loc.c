/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  get_rec_loc.c: Get the receiver locations for the current source
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/02/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void get_rec_loc()
/*< Get the receiver locations for the current source >*/
{
    extern int i_src, n_rec;
    extern int *ix_rec, *iz_rec;
    extern int **ix_rec_all, **iz_rec_all;
    extern float *ixo_rec, *izo_rec;
    extern float **ixo_rec_all, **izo_rec_all;

    int i_rec;

    for (i_rec = 0; i_rec < n_rec; i_rec++) {
        ix_rec[i_rec] = ix_rec_all[i_src][i_rec];
        iz_rec[i_rec] = iz_rec_all[i_src][i_rec];
        ixo_rec[i_rec] = ixo_rec_all[i_src][i_rec];
        izo_rec[i_rec] = izo_rec_all[i_src][i_rec];
    }
}
