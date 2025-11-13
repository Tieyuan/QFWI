/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  apply_gf_smoothing.c: Apply Gaussian smoothing
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/24/2021
--------------------------------------------------------------------------------*/

#include <rsf.h>
#include <fd.h>

void apply_gf_smoothing(int nrx_gf, int nrz_gf, int nx, int nz, float **gf, float **m, float **ms)
/*< Apply Gaussian smoothing >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nrx_gf: radius of the Gaussian filter in the x-direction
     *      nrz_gf: radius of the Gaussian filter in the z-direction
     *      nx: number of grid points (x-direction) of the model to be smoothed
     *      nz: number of grid points (z-direction) of the model to be smoothed
     *      gf: Gaussian filter (normalized)
     *      m: model to be smoothed
     *  Output
     *      ms: smoothed model
    ----------------------------------------------------------------------------*/

    extern float **c;  
    extern float i_sigma_x, i_sigma_z, c0m_u;

    int ix, iz, ixf, izf, x1, x2, z1, z2, ixs, izs;
    float **m0;
    float i_vsigma_x, i_vsigma_z;
    float sum;

    // Backup the unsmoothed model
    m0 = sf_floatalloc2(nz, nx);
    copy_array_2d(nx, nz, m, m0);

    // Apply the Gaussian smoothing filter
    for (ix = 0; ix < nx; ix ++) {
        for (iz = 0; iz < nz; iz++) {
            
            ms[ix][iz] = 0.;
            x1 = (ix - nrx_gf)     > 0  ? (-nrx_gf) : (-ix);
            x2 = (ix + nrx_gf + 1) < nx ? (nrx_gf) : (nx - ix - 1);
            z1 = (iz - nrz_gf)     > 0  ? (-nrz_gf) : (-iz);
            z2 = (iz + nrz_gf + 1) < nz ? (nrz_gf) : (nz - iz - 1);
            
	    i_vsigma_x = (float)(nrx_gf) / 3;
	    i_vsigma_z = (float)(nrz_gf) / 3;
/*
            sum = 0.;
            for (ixs = -nrx_gf; ixs <= nrx_gf; ixs++) {
                for (izs = -nrz_gf; izs <= nrz_gf; izs++) {
                    gf[ixs + nrx_gf][izs + nrz_gf] = exp(- pow(ixs, 2) / (2 * pow(i_vsigma_x * c[ix][iz] / c0m_u, 2)) - pow(izs, 2) / (2 * pow(i_vsigma_z * c[ix][iz] / c0m_u, 2)));
                    sum += gf[ixs + nrx_gf][izs + nrz_gf];
                }
            }

            // Normalization
            for (ixs = -nrx_gf; ixs <= nrx_gf; ixs++) {
                for (izs = -nrz_gf; izs <= nrz_gf; izs++) {
                    gf[ixs + nrx_gf][izs + nrz_gf] /= sum;
                }
            }
*/
            for (ixf = x1 ; ixf <= x2; ixf++) {
                for (izf = z1; izf <= z2; izf++) {
                    ms[ix][iz] += gf[ixf + nrx_gf][izf + nrz_gf] * m0[ix + ixf][iz + izf];
                }
            }
        }
    }

    free(m0);
}
