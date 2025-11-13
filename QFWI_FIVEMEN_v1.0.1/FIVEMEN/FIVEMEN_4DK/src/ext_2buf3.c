/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_2buf3.c: Extract wavefield snapshots to a 3-slice buffer
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/26/2020
--------------------------------------------------------------------------------*/

#include <fd.h>

void ext_2buf3(float ***buf3p)
/*< Extract wavefield snapshots to a 3-slice buffer >*/
{
    /*----------------------------------------------------------------------------
     *  Output
     *      buf3p: 3-slice buffer for the wavefield snapshots
    ----------------------------------------------------------------------------*/

    extern int nx, nz, it;
    extern float **p;
    int ix, iz;

    // Save the first two time slices to the buffer
    if (it < 3) {
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                buf3p[it][ix][iz] = p[ix][iz];
            }
        }
        return;
    }

    // Rotate the buffer
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            buf3p[0][ix][iz] = buf3p[1][ix][iz];
            buf3p[1][ix][iz] = buf3p[2][ix][iz];
        }
    }

    // Save the wavefield snapshot to the buffer
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            buf3p[2][ix][iz] = p[ix][iz];
        }
    }
}