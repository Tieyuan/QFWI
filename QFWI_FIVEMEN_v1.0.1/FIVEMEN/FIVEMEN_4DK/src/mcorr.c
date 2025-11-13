/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  mcorr.c: Model space vector (2-D array) correlation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/16/2020
--------------------------------------------------------------------------------*/

void mcorr(int nx, int nz, int n_pml, float **m1_c, float **m1_g, float **m2_c, float **m2_g, float *c)
/*< Model space vector (2-D array) correlation >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:    number of grid points on the x axis
     *      nz:    number of grid points on the z axis
     *      n_pml: width of the PML sponge
     *      m1_c:  1st model space vector (c part)
     *      m1_g:  1st model space vector (g part)
     *      m2_c:  2nd model space vector (c part)
     *      m2_g:  2nd model space vector (g part)
     *  Output
     *      c:     correlation
     *  
     *  Theory
     *      c = m1' * m2
    ----------------------------------------------------------------------------*/

    int ix, iz;
    *c = 0.;

    // Velocity (c) part correlation
    for (ix = n_pml; ix < nx - n_pml; ix++) {
        for (iz = n_pml; iz < nz - n_pml; iz++) {
            *c += m1_c[ix][iz] * m2_c[ix][iz];
        }
    }

    // Attenuation (gamma) part correlation
    for (ix = n_pml; ix < nx - n_pml; ix++) {
        for (iz = n_pml; iz < nz - n_pml; iz++) {
            *c += m1_g[ix][iz] * m2_g[ix][iz];
        }
    }

}