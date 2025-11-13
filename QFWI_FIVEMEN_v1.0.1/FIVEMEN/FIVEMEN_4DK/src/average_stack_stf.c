/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  average_stack_stf.c: Compute an average stack of stf
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <math.h>
#include <fd.h>

void average_stack_stf()
{
    extern int n_src;
    extern int nt_stf;
    extern float **stf, *asstf; 

    int it, i_src;

    memset(asstf, 0, nt_stf * sizeof(float));
    for (i_src = 0; i_src < n_src; i_src++) {
        for (it = 0; it < nt_stf; it++) {
	    asstf[it] = asstf[it] + stf[i_src][it] / (float)(n_src);
	}
    }
}
