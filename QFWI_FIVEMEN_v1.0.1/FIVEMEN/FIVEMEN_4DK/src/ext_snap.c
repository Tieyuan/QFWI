/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_snap.c: Extract wavefield snapshots
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <omp.h>

void ext_snap(float ***s)
/*< Extract wavefield snapshots (for forward simulation) >*/
{
    extern int nx, nz, it;
    extern float **p;
    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            s[it][ix][iz] = p[ix][iz];
        }
    }
}