/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_mod.c: Load the seismic data and determine some simulation parameters
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/02/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void load_dat()
/*< Load the seismic data and determine some simulation parameters >*/
{
    extern int n_src, n_rec, nt;
    extern float dt;
    extern float ***dat;
    extern sf_file F_dat;
    sf_axis asrc, arec, at;

    // Read the seismic data information
    arec = sf_iaxa(F_dat, 1);   // Receiver axis
    at   = sf_iaxa(F_dat, 2);   // Time axis
    asrc = sf_iaxa(F_dat, 3);   // Source axis

    n_src = sf_n(asrc);
    n_rec = sf_n(arec);
    nt    = sf_n(at);
    dt    = sf_d(at);

    // Load the seismic data
    dat = sf_floatalloc3(n_rec, nt, n_src);
    sf_floatread(dat[0][0], n_rec * nt * n_src, F_dat);
}