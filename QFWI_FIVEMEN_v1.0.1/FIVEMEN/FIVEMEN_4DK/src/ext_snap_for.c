/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_snap_for.c: Extract wavefield snapshots (for forward simulation)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <omp.h>

void ext_snap_for(int it_s, float **p, float ***s_p)
/*< Extract wavefield snapshots (for forward simulation output) >*/
{
    extern int nx, nz;
    int ix, iz;

    // if (it % nsdt != 0)     return;     // extract snapshots every nsdt time steps

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            s_p[it_s][ix][iz] = p[ix][iz];
        }
    }
}