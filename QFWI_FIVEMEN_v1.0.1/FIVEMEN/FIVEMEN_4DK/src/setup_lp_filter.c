/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_lp_filter.c: Set up the low-pass filter
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void setup_lp_filter()
/*< Set up the low-pass filter >*/
{
    extern int nx, nz;
    extern float dx, dz, c_max, fc;
    extern float **k, **lpfilter;
    extern const float LP_ALPHA;
    float d_min, k_max, kc;

    // Get the cut-off wavenumber (kc)
    d_min = (dx < dz) ? dx : dz;
    k_max = SF_PI / d_min;
    kc = 2 * SF_PI * fc / c_max;
    kc = (kc < k_max) ? kc : k_max;

    // Use the 2-D Tukey window as the low-pass filter
    lpfilter = sf_floatalloc2(nz, nx);
    tukey2d(nx, nz, LP_ALPHA, kc, k, lpfilter);
}