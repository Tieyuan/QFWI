/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  J_waveform.c: Waveform objective function between two traces
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/

#include <math.h>

void J_waveform(int nt, float dt, float *u, float *d, float *J)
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
     *      J = 1/2 * |u - d|^2
     *        = 1/2 * integral( (u(t) - d(t)) ^ 2, dt)
    ----------------------------------------------------------------------------*/

    int it;
    float r;

    *J = 0;
    for (it = 0; it < nt; it++) {
        r = u[it] - d[it];
        *J += pow(r, 2) * dt / 2;
    }
}