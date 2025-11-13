/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  update_rz.c: Update the acoustic density rz from particle velocity uz
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void update_rz()
/*< Update the acoustic density rz from particle velocity uz >*/
{
    // drz/dt = -rho * duz/dz

    extern int nx, nz;
    extern float dz, dt;
    extern float *pml_z;
    extern float **uz_sgz, **duz, **rho, **rz;
    int ix, iz;

    fd_ddz_neg(nx, nz, uz_sgz, duz);    // Compute duz

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {   // Update rz
            rz[ix][iz] = pml_z[iz] * (pml_z[iz] * rz[ix][iz] - rho[ix][iz] * duz[ix][iz] / dz * dt);
        }
    }
}