/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  envelope.c: Generate the envelope of a time series
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/12/2020
--------------------------------------------------------------------------------*/

#include <fd.h>

void envelope(int nt, float dt, float *u, float *Eu)
/*< Generate the envelope of a time series >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt: number of time steps
     *      dt: time interval
     *      u:  time series
     *  Output
     *      Eu: Envelope
     * 
     *  Theory:
     *      Eu = sqrt(u ^ 2 + (Hu) ^ 2)
     *      Hu: Hilbert transform of u
    ----------------------------------------------------------------------------*/

    int it;
    
    // Hilbert transform
    hilbert(nt, dt, u, Eu);

    // Assemble envelope
    for (it = 0; it < nt; it++) {
        Eu[it] = sqrt(pow(u[it], 2) + pow(Eu[it], 2));
    }
}