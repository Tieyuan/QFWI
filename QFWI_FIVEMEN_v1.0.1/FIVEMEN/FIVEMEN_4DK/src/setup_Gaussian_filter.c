/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_Gaussian_filter.c: Set up the Gaussian filter for search direction smoothing
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/24/2021
--------------------------------------------------------------------------------*/

#include <rsf.h>

void setup_Gaussian_filter()
/*< Set up the Gaussian filter for search direction smoothing >*/
{
    /*----------------------------------------------------------------------------
     *  Theory
     *      G(x, y) = normalize(exp( - x^2 / (2*sigma_x^2) - z^2 / (2*sigma_z^2)))
    ----------------------------------------------------------------------------*/

    extern bool usesmo;
    extern int nrx_gf, nrz_gf, nrx_gf_g, nrz_gf_g;
    extern float i_sigma_x, i_sigma_z;
    extern float **gf, **gf_g;
    
    int ix, iz;
    float sum;

    if (usesmo) {

        // Radius of the filter (standard deviation times 3)
        nrx_gf = round(i_sigma_x * 3);
        nrz_gf = round(i_sigma_z * 3);
        nrx_gf_g = round(i_sigma_x * 3 * 2);
        nrz_gf_g = round(i_sigma_z * 3 * 2);
//        nrx_gf_g = round(i_sigma_x * 3);
//        nrz_gf_g = round(i_sigma_z * 3);

        // Set up the Gaussian filter
        gf = sf_floatalloc2(nrz_gf * 2 + 1, nrx_gf * 2 + 1);
        gf_g = sf_floatalloc2(nrz_gf_g * 2 + 1, nrx_gf_g * 2 + 1);

        sum = 0.;
        for (ix = -nrx_gf; ix <= nrx_gf; ix++) {
            for (iz = -nrz_gf; iz <= nrz_gf; iz++) {
                gf[ix + nrx_gf][iz + nrz_gf] = exp(- pow(ix, 2) / (2 * pow(i_sigma_x, 2)) - pow(iz, 2) / (2 * pow(i_sigma_z, 2)));
                sum += gf[ix + nrx_gf][iz + nrz_gf];
            }
        }

        // Normalization
        for (ix = -nrx_gf; ix <= nrx_gf; ix++) {
            for (iz = -nrz_gf; iz <= nrz_gf; iz++) {
                gf[ix + nrx_gf][iz + nrz_gf] /= sum;
            }
        }

        sum = 0.;
        for (ix = -nrx_gf_g; ix <= nrx_gf_g; ix++) {
            for (iz = -nrz_gf_g; iz <= nrz_gf_g; iz++) {
                gf_g[ix + nrx_gf_g][iz + nrz_gf_g] = exp(- pow(ix, 2) / (2 * pow(i_sigma_x * 2, 2)) - pow(iz, 2) / (2 * pow(i_sigma_z * 2, 2)));
                sum += gf_g[ix + nrx_gf_g][iz + nrz_gf_g];
            }
        }

        // Normalization
        for (ix = -nrx_gf_g; ix <= nrx_gf_g; ix++) {
            for (iz = -nrz_gf_g; iz <= nrz_gf_g; iz++) {
                gf_g[ix + nrx_gf_g][iz + nrz_gf_g] /= sum;
            }
        }
    }
}
