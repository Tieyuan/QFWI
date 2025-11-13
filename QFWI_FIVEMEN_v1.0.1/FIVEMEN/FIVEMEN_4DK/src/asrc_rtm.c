/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  asrc_rtm.c: Adjoint source for the reverse-time migration (back-propagate data)
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/

void asrc_rtm(int nt, float *d, float *asrc)
/*< Adjoint source for the reverse-time migration (back-propagate data) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt:   number of time steps
     *      d:    data trace
     *  Output
     *      asrc: adjoint source
     * 
     *  Theory:
     *      adj_src = d     (before time reversal)
    ----------------------------------------------------------------------------*/

    int it;

    for (it = 0; it < nt; it++) {
        asrc[nt - it - 1] = d[it];
    }
}