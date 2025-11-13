/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_trace.c: Extract a 1-D trace from a 2-D gather
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/
void ext_trace(int i_trace, int nt, float **g, float *t)
/*< Extract a 1-D trace from a 2-D gather >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      i_trace: trace index
     *      nt:      number of time steps
     *      g:       2-D seismic shot gather
     *  Output
     *      t:       1-D seismic trace
    ----------------------------------------------------------------------------*/

    int it;

    #pragma omp parallel for private(it)
    for (it = 0; it < nt; it++) {
        t[it] = g[it][i_trace];
    }
}