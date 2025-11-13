/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_f_axis.c: Set up the frequency axis
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/12/2020
--------------------------------------------------------------------------------*/
#include <math.h>

void setup_f_axis(int nt, float dt, float *f)
/*< Set up the frequency axis >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt: number of points on the time axis
     *      dt: time interval
     *  Output
     *      f:  frequency axis
    ----------------------------------------------------------------------------*/

    int i;
    float df;

    df = 1 / (dt * nt);
    f[0] = 0;
    for (i = 1; i < (nt + 1) / 2; i++) {
        f[i] = i * df;
        f[nt - i] = -i * df;
    }
    if (nt % 2 == 0)    f[nt / 2] = (nt / 2) * df;
}