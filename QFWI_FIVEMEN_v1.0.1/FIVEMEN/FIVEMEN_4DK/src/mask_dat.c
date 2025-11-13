/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  mask_dat.c: Apply mask on the data
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/02/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void mask_dat()
/*< Apply mask on the data >*/
{
    extern bool usedmask;
    extern int n_src, n_rec, nt;
    extern float ***dmask, ***dat;

    int isrc, irec, it;

    if (usedmask) {
        for (isrc = 0; isrc < n_src; isrc++) {
            for (it = 0; it < nt; it++) {
                for (irec = 0; irec < n_rec; irec++) {
                    dat[isrc][it][irec] = dat[isrc][it][irec] * dmask[isrc][it][irec];
                }
            }
        }
    }
}