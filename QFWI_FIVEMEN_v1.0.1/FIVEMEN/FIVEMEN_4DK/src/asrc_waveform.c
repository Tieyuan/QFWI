/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  asrc_waveform.c: Adjoint source (dJ / du) for the waveform objective function
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/

void asrc_waveform(int nt, float *u, float *d, float *asrc)
/*< Adjoint source (dJ / du) for the waveform objective function >*/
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
     *      dJ / du = u - d     (before time reversal)
    ----------------------------------------------------------------------------*/

    int it;

    for (it = 0; it < nt; it++) {
        asrc[nt - it - 1] = u[it] - d[it];
    }
}