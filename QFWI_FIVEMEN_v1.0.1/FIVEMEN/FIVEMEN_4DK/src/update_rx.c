/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  update_rx.c: Update the acoustic density rx from particle velocity ux
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void update_rx()
/*< Update the acoustic density rx from particle velocity ux >*/
{
    // drx/dt = -rho * dux/dx

    extern int nx, nz;
    extern float dx, dt;
    extern float *pml_x;
    extern float **ux_sgx, **dux, **rho, **rx;
    int ix, iz;

    fd_ddx_neg(nx, nz, ux_sgx, dux);    // Compute dux

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {   // Update rx
            rx[ix][iz] = pml_x[ix] * (pml_x[ix] * rx[ix][iz] - rho[ix][iz] * dux[ix][iz] / dx * dt);
        }
    }
}