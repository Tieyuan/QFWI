/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  J_amplitude.c: Amplitude objective function between two traces
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/

#include <math.h>

void J_amplitude(int nt, float dt, float *u, float *d, float *J)
/*< Amplitude objective function between two traces >*/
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
     *      J = dA ^ 2 / 2
     * 
     *      dA = (Au - Ad) / Ad
     *      Au = sqrt(integral(u ^ 2, dt))
     *      Ad = sqrt(integral(d ^ 2, dt))
    ----------------------------------------------------------------------------*/

    int it;
    float Au, Ad, dA;

    Au = 0.;
    Ad = 0.;

    for (it = 0; it < nt; it++) {
        Au += pow(u[it], 2) * dt;
        Ad += pow(d[it], 2) * dt;
    }
    Au = sqrt(Au);
    Ad = sqrt(Ad);

    dA = (Au - Ad) / Ad;
    *J = pow(dA, 2) / 2;
}