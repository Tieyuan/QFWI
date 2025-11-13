/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  wipe_sponge.c: Wipe out the values in the PML sponges
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/01/2021
--------------------------------------------------------------------------------*/
#include <omp.h>

void wipe_sponge(int nx, int nz, int n_pml, float **v_in, float **v)
/*< Wipe out the values in the PML sponges >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:    number of grid points on the x axis
     *      nz:    number of grid points on the z axis
     *      n_pml: number of grid points for the PML sponges
     *      v:     input model
     *  Output
     *      v:     output model with values in the PML sponges wiped out
    ----------------------------------------------------------------------------*/
    
    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if ((ix >= n_pml) && (iz >= n_pml) && (ix < nx - n_pml) && (iz < nz - n_pml)) {
                v[ix][iz] = v_in[ix][iz];
            } else {
                v[ix][iz] = 0.;
            }
        }
    }    
}