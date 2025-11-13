/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  add_for_src.c: Add additive pressure point source for forward simulation
 *                 Kaiser-windowed sinc function is applied for arbitrary source positioning (Hicks, 2002)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void add_for_src()
/*< Add additive pressure point source for forward simulation >*/
{
    extern int nt_stf, i_src, it;
    extern int *ix_src, *iz_src;
    extern float *ixo_src, *izo_src;
    extern float dx, dz;
    extern float **p, **stf;
    extern float **skwsx, **skwsz;

    int isxi, iszi;
    int ix, iz;
    int R;

    R = 4;

    if (it < nt_stf){
       for (iz = 0; iz < 2 * R; iz++) {
	   for (ix = 0; ix < 2 * R; ix++) {
               isxi = (int)(ixo_src[i_src]) - R + 1 + ix;
               iszi = (int)(izo_src[i_src]) - R + 1 + iz;
	       p[isxi][iszi] += stf[i_src][it] / dx / dz * skwsx[i_src][ix] * skwsz[i_src][iz];
	   }
       }	   
//       p[ix_src[i_src]][iz_src[i_src]] += stf[i_src][it] / dx / dz;
    }	
}
