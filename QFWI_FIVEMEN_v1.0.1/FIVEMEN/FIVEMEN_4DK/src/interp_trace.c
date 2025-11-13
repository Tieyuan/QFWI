/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  interp_trace.c: Interpolate 1-D trace with higher sampling (interpolation) rate
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/
void interp_trace(int nt, int r_int, float *d, float *di)
/*< Interpolate 1-D trace with higher sampling (interpolation) rate >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt:    number of time steps
     *      r_int: interpolation rate (new sampling rate / original sampling rate)
     *      d:     original trace
     *  Output
     *      di:    interpolated trace
    ----------------------------------------------------------------------------*/

    int it, j;

    for (it = 0; it < nt - 1; it++) {
        for (j = 0; j < r_int; j++) {
            di[it * r_int + j] = d[it] + (d[it + 1] - d[it]) / (float)r_int * (float)j;
        }
    }
    di[(nt - 1) * r_int] = d[nt - 1];
}