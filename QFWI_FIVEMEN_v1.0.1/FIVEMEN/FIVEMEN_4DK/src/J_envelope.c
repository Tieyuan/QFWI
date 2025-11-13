/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  J_envelope.c: Envelope objective function between two traces
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/12/2020
--------------------------------------------------------------------------------*/

#include <fd.h>

void J_envelope(int nt, float dt, float *u, float *d, float *J)
/*< Envelope objective function between two traces >*/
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
     *      J = integral((Eu - Ed) ^ 2, dt) / 2
    ----------------------------------------------------------------------------*/

    int it;
    float *Eu, *Ed;

    // Memory allocation
    Eu = sf_floatalloc(nt);
    Ed = sf_floatalloc(nt);

    // Generate envelope
    envelope(nt, dt, u, Eu);
    envelope(nt, dt, d, Ed);

    // Compute residual
    for (it = 0; it < nt; it++) {
        *J += pow(Eu[it] - Ed[it], 2) * dt / 2;
    }

    // Free variables
    free(Eu); free(Ed);
}