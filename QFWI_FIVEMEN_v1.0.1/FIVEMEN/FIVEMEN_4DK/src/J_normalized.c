/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  J_normalized.c: Trace-by-trace-normalized waveform objective (global correlation) function between two traces
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <math.h>

void J_normalized(int nt, float dt, float *u, float *d, float *J)
/*< Waveform objective function between two traces >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt: number of time steps
     *      dt: time interval
     *      u:  synthetic trace
     *      d:  data trace
     *  Output
     *      J: objective function
     * 
     *  Theory:
     *      J = -(u/|u|)*(d/|d|)
    ----------------------------------------------------------------------------*/

    int it;
    float nd, nu, nc;

    nu = 0.f;
    nd = 0.f;
    nc = 0.f;
    for (it = 0; it < nt; it++) {
        nu += pow(u[it], 2) * dt;
        nd += pow(d[it], 2) * dt;
    }
    nu = sqrt(nu);
    nd = sqrt(nd);
    for (it = 0; it < nt; it++) {
        if (nu > 1.e-30f && nd > 1.e-30f) {
           nc += (u[it]/nu)*(d[it]/nd) * dt;
	}
    }
    *J = -nc;
}
