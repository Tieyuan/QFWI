/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  extrap_sponge.c: Extrapolate the values in the PML sponges
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/02/2020
--------------------------------------------------------------------------------*/
#include <omp.h>

void extrap_sponge(int nx, int nz, int n_pml, float **v_in, float **v)
/*< Extrapolate the values in the PML sponges >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:    number of grid points on the x axis
     *      nz:    number of grid points on the z axis
     *      n_pml: number of grid points for the PML sponges
     *      v_in:  input model
     *  Output
     *      v:     output model with values in the PML sponges extrapolated
    ----------------------------------------------------------------------------*/

    int nx0, nz0, ix, iz;

    nx0 = nx - 2 * n_pml;
    nz0 = nz - 2 * n_pml;

    // Interior
    #pragma omp parallel for private(ix, iz)
    for (ix = n_pml; ix < nx0 + n_pml; ix++) {
        for (iz = n_pml; iz < nz0 + n_pml; iz++) {
            v[ix][iz] = v_in[ix][iz];
        }
    }

    // Top and bottom sponge
    #pragma omp parallel for private(ix, iz)
    for (ix = n_pml; ix < nx0 + n_pml; ix++) {
        for (iz = 0; iz < n_pml; iz++) {
            v[ix][iz] = v[ix][n_pml];
        }
        
        for (iz = nz0 + n_pml; iz < nz; iz++) {
            v[ix][iz] = v[ix][nz0 + n_pml - 1];
        }
    }

    // Left and right sponge
    #pragma omp parallel for private(ix, iz)
    for (iz = 0; iz < nz; iz++) {
        for (ix = 0; ix < n_pml; ix++) {
            v[ix][iz] = v[n_pml][iz];
        }

        for (ix = nx0 + n_pml; ix < nx; ix++) {
            v[ix][iz] = v[nx0 + n_pml - 1][iz];
        }
    }
}