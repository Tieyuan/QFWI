/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  mcorr.c: Model space (single-parameter) vector (2-D array) correlation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/07/2021
--------------------------------------------------------------------------------*/

void mcorr1(int nx, int nz, int n_pml, float **m1, float **m2, float *c)
/*< Model space (single-parameter) vector (2-D array) correlation >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:    number of grid points on the x axis
     *      nz:    number of grid points on the z axis
     *      n_pml: width of the PML sponge
     *      m1:    1st model space vector
     *      m2:    2nd model space vector
     *  Output
     *      c:     correlation
     *  
     *  Theory
     *      c = m1' * m2
    ----------------------------------------------------------------------------*/

    int ix, iz;
    *c = 0.;

    for (ix = n_pml; ix < nx - n_pml; ix++) {
        for (iz = n_pml; iz < nz - n_pml; iz++) {
            *c += m1[ix][iz] * m2[ix][iz];
        }
    }

}