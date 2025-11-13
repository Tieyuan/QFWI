/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  add_sponge.c: Add sponges on the four boundaries of models
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <omp.h>

void add_sponge(int nx0, int nz0, int n_pml, float **v_in, float **v)
/*< Add sponges on the four boundaries of models >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx0:   number of grid points on the original x axis
     *      nz0:   number of grid points on the original z axis
     *      n_pml: number of grid points for the PML sponges
     *  Output
     *      v:     values of the entire model after padding the PML sponges
    ----------------------------------------------------------------------------*/

    int nx, nz, ix, iz;
    
    nx = nx0 + 2 * n_pml;
    nz = nz0 + 2 * n_pml;

    // Interior
    #pragma omp parallel for private(ix, iz)
    for (ix = n_pml; ix < nx0 + n_pml; ix++) {
        for (iz = n_pml; iz < nz0 + n_pml; iz++) {
            v[ix][iz] = v_in[ix-n_pml][iz-n_pml];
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