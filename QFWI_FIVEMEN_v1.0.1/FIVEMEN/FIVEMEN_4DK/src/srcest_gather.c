/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  srcest_gather.c: Gather estimated source signatures
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <math.h>
#include <fd.h>

void srcest_gather()
{
    extern int n_src;
    extern int nt_stf;
    extern int *ietrc;
    extern float estecut, estlcut, dt, estecuts, estlcuts;
    extern float **estf;
    extern float **stf; 

    int it, i_src, iestecut, iestlcut, iestecuts, iestlcuts;

    iestecut = (int)(estecut / dt);
    iestlcut = (int)(estlcut / dt);
    iestecuts = (int)(estecuts / dt);
    iestlcuts = (int)(estlcuts / dt);
    memset(stf[0], 0, nt_stf * n_src * sizeof(float));
    for (i_src = 0; i_src < n_src; i_src++) {
        for (it = 0; it < nt_stf; it++) {
            if (it <= iestecuts) {
	       stf[i_src][it] = 0.;
            }
            if (it > iestecuts && it < iestecut) {
	       stf[i_src][it] = estf[i_src][it] * pow((0.5 * (1. - cos(M_PI * (float)(it - iestecuts) / (float)(iestecut - iestecuts)))), 1);
            }
            if (it >= iestecut && it < iestlcut) {
	       stf[i_src][it] = estf[i_src][it];
            }
            if (it >= iestlcut && it < iestlcuts) {
	       stf[i_src][it] = estf[i_src][it] * pow((0.5 * (1. + cos(M_PI * (float)(it - iestlcut) / (float)(iestlcuts - iestlcut)))), 1);
            }
            if (it >= iestlcuts) {
	       stf[i_src][it] = 0.;
            }
	}
    }
}
