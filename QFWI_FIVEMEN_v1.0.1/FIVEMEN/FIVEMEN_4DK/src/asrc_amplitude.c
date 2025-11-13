/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  asrc_waveform.c: Adjoint source (dJ / du) for the amplitude objective function
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/

#include <math.h>

void asrc_amplitude(int nt, float dt, float *u, float *d, float *asrc)
/*< Adjoint source (dJ / du) for the amplitude objective function >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt:   number of time steps
     *      dt:   time interval
     *      u:    synthetic trace
     *      d:    data trace
     *  Output
     *      asrc: adjoint source
     * 
     *  Theory:
     *      dJ / du = dA * u / (Au * Ad)    (before time reversal)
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

    for (it = 0; it < nt; it++) {
        asrc[nt - it - 1] = dA * u[it] / (Au * Ad);
    }
}