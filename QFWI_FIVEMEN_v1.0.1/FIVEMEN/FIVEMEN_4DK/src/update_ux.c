/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  update_ux.c: Update the particle velocity ux from acoustic pressure p
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void update_ux()
/*< Update the particle velocity ux from acoustic pressure p >*/
{
    // dux/dt = - 1/rho * dp/dx

    extern int nx, nz;
    extern float dx, dt;
    extern float *pml_x_sgx;
    extern float **p, **dp, **rho_sgx_inv, **ux_sgx;
    int ix, iz;

    fd_ddx_pos(nx, nz, p, dp);          // Compute dp

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {   // Update ux
            ux_sgx[ix][iz] = pml_x_sgx[ix] * \
                (pml_x_sgx[ix] * ux_sgx[ix][iz] - rho_sgx_inv[ix][iz] * dp[ix][iz] / dx * dt);
        }
    }

}