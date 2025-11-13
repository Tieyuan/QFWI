/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_dmask.c: Load the data mask
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/02/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void load_dmask()
/*< Load the data mask >*/
{
    extern bool usedmask;
    extern int n_src, n_rec, nt;
    extern float ***dmask;
    extern sf_file F_dmask;

    if (usedmask) {
        dmask = sf_floatalloc3(n_rec, nt, n_src);                   // Allocate memory
        sf_floatread(dmask[0][0], n_rec * nt * n_src, F_dmask);     // Load data mask
    }
}