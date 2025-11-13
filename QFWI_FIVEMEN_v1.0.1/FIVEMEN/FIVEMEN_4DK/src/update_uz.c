/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  update_uz.c: Update the particle velocity uz from acoustic pressure p
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void update_uz()
/*< Update the particle velocity uz from acoustic pressure p >*/
{
    // duz/dt = - 1/rho * dp/dz

    extern int nx, nz;
    extern float dz, dt;
    extern float *pml_z_sgz;
    extern float **p, **dp, **rho_sgz_inv, **uz_sgz;
    int ix, iz;

    fd_ddz_pos(nx, nz, p, dp);          // Compute dp

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {   // Update uz
            uz_sgz[ix][iz] = pml_z_sgz[iz] * \
                (pml_z_sgz[iz] * uz_sgz[ix][iz] - rho_sgz_inv[ix][iz] * dp[ix][iz] / dz * dt);
        }
    }

}
