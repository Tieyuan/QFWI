/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_density.c: Set up density (and inverse density on the staggered grid)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <omp.h>

void setup_density(int nx, int nz, float **rho, \
                   float **rho_sgx, float **rho_sgz, float **rho_sgx_inv, float **rho_sgz_inv)
/*< Set up density (and inverse density on the staggered grid) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:          number of grid points on the x axis
     *      nz:          number of grid points on the z axis
     *      rho:         density model
     *  Output
     *      rho_sgx:     density on the staggered grid (x-offset)
     *      rho_sgz:     density on the staggered grid (z-offset)
     *      rho_sgx_inv: inverse density on the staggered grid (x-offset)
     *      rho_sgz_inv: inverse density on the staggered grid (z-offset)
    ----------------------------------------------------------------------------*/

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx - 1; ix++){
        for (iz = 0; iz < nz; iz++){
            rho_sgx[ix][iz] = (rho[ix][iz] + rho[ix + 1][iz]) / 2;
	    rho_sgx_inv[ix][iz] = 0.;
	    if (rho_sgx[ix][iz] > 1.e-10f) {
               rho_sgx_inv[ix][iz] = 1. / rho_sgx[ix][iz];
	    }
        }
    }

    #pragma omp parallel for private(iz)
    for (iz = 0; iz < nz; iz++){
        rho_sgx[nx - 1][iz] = rho[nx - 1][iz];
        rho_sgx_inv[nx - 1][iz] = 0.;
	if (rho_sgx[nx - 1][iz] > 1.e-10f) {
           rho_sgx_inv[nx - 1][iz] = 1. / rho_sgx[nx - 1][iz];
	}
    }

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++){
        for (iz = 0; iz < nz - 1; iz++){
            rho_sgz[ix][iz] = (rho[ix][iz] + rho[ix][iz + 1]) / 2;
	    rho_sgz_inv[ix][iz] = 0.;
	    if (rho_sgz[ix][iz] > 1.e-10f) {
               rho_sgz_inv[ix][iz] = 1. / rho_sgz[ix][iz];
	    }
        }
    }
    
    #pragma omp parallel for private(ix)
    for (ix = 0; ix < nx; ix++){
        rho_sgz[ix][nz - 1] = rho[ix][nz - 1];
        rho_sgz_inv[ix][nz - 1] = 0.;
	if (rho_sgz[ix][nz - 1] > 1.e-10f) {
           rho_sgz_inv[ix][nz - 1] = 1. / rho_sgz[ix][nz - 1];
	}
    }
}
