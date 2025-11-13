/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_final2.c: Output final models (velocity and attenuation)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/09/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void write_final2(int iter)
/*< Output final models (velocity and attenuation) >*/
{
    /*----------------------------------------------------------------------------
     *  Theory
     *      Q   = 1 / tan(pi * gamma)
     *      c0m = c0 * (f0m / f0) ^ gamma
     *          = c / cos(pi*gamma/2) * (f0m / f0) ^ gamma
    ----------------------------------------------------------------------------*/

    extern bool oip;
    extern int nx, nz, nx0, nz0, n_pml;
    extern float f0, f0_m;
    extern float **c, **gam;
    extern sf_file F_Hc, F_Hg, F_c0f, F_Qf;

    int ix, iz;
    float **c0mf, **Qf;    

    // Output c and gamma models (intermediate products)
    if (oip) {
        write_mas_dat(nx * nz, c[0],   F_Hc);       // Output velocity (c) model
        write_mas_dat(nx * nz, gam[0], F_Hg);       // Output attenuation (gamma) model
    }
    
    // Memory allocation for the final model
    c0mf = sf_floatalloc2(nz0, nx0);
    Qf   = sf_floatalloc2(nz0, nx0);

    // Convert media parameters to final models and remove PML sponges
    #pragma omp parallel for private (ix, iz)
    for (ix = 0; ix < nx0; ix++) {
        for (iz = 0; iz < nz0; iz++) {
            Qf[ix][iz] = 1 / tan(SF_PI * gam[ix + n_pml][iz + n_pml]);
            c0mf[ix][iz] = c[ix + n_pml][iz + n_pml] / cos(SF_PI * gam[ix + n_pml][iz + n_pml] / 2) * pow(f0_m / f0, gam[ix + n_pml][iz + n_pml]);
        }
    }

    // Output final models
    write_mas_dat(nx0 * nz0, c0mf[0], F_c0f);
    write_mas_dat(nx0 * nz0, Qf[0],   F_Qf);

    // Free variables
    free(c0mf); free(Qf);
}
