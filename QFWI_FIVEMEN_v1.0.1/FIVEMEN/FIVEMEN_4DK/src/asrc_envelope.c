/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  asrc_envelope.c: Adjoint source (dJ / du) for the envelope objective function
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/

// #include <math.h>
#include <fd.h>

void asrc_envelope(int nt, float dt, float *u, float *d, float *asrc)
/*< Adjoint source (dJ / du) for the envelope objective function >*/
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
     *      dJ / du = (Eu - Ed) / Eu * u - H{(Eu - Ed) / Eu * H{u}}     (before time reversal)
     *      E: envelope
     *      H: Hilbert transform
    ----------------------------------------------------------------------------*/

    int it;
    float *Eu, *Ed, *Hu, *a, *Ha;

    // Memory allocation
    Eu = sf_floatalloc(nt);
    Ed = sf_floatalloc(nt);
    Hu = sf_floatalloc(nt);
    a  = sf_floatalloc(nt);
    Ha = sf_floatalloc(nt);

    // Compute envelope
    envelope(nt, dt, u, Eu);
    envelope(nt, dt, d, Ed);

    // Construct the 2nd term a and its Hilbert transform Ha
    hilbert(nt ,dt, u, Hu);
    for (it = 0; it < nt; it++) {
        a[it] = (Eu[it] - Ed[it]) / Eu[it] * Hu[it];
        if (Eu[it] == 0)    a[it] = 0.;     // Handle zero denominator
    }
    hilbert(nt, dt, a, Ha);

    // Assemble adjoint source
    for (it = 0; it < nt; it++) {
        asrc[nt - it - 1] = (Eu[it] - Ed[it]) / Eu[it] * u[it] - Ha[it];
        if (Eu[it] == 0)    asrc[nt - it - 1] = - Ha[it];     // Handle zero denominator
    }

    // Free variables
    free(Eu); free(Ed); free(Hu); free(a); free(Ha);
}