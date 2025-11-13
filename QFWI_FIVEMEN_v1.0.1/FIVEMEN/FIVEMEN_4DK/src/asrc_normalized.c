/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  asrc_normalized.c: Adjoint source (dJ / du) for the normalized waveform (global correlation) objective function
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <math.h>

void asrc_normalized(int nt, float dt, float *u, float *d, float *asrc)
/*< Adjoint source (dJ / du) for the normalized waveform objective function >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt:   number of time steps
     *      u:    synthetic trace
     *      d:    data trace
     *  Output
     *      asrc: adjoint source
     * 
     *  Theory:
     *      dJ / du = (1/|u|)((u/|u|)*((u/|u|)*(d/|d|)) - (d/|d|))     (before time reversal)
    ----------------------------------------------------------------------------*/

    int it;
    float nd, nu, nc;

    nu = 0;
    nd = 0;
    nc = 0;
    for (it = 0; it < nt; it++) {
        nu += pow(u[it], 2) * dt;
        nd += pow(d[it], 2) * dt;
    }
    nu = sqrt(nu);
    nd = sqrt(nd);
    for (it = 0; it < nt; it++) {
        if (nu > 1.e-30 && nd > 1.e-30) {
           nc += (u[it]/nu)*(d[it]/nd) * dt;
	}
    }
    for (it = 0; it < nt; it++) {
        if (nu > 1.e-30 && nd > 1.e-30) {
           asrc[nt - it - 1] = (1./nu)*((u[it]/nu)*nc - (d[it]/nd));
	}
    }
}
