/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_hor_filter.c: Set up the horizontal filter to remove the high-dipping swing artifacts
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/31/2021
--------------------------------------------------------------------------------*/

#include <rsf.h>
#include <fftw3.h>

void setup_hor_filter()
/*< Set up the horizontal filter to remove the high-dipping swing artifacts >*/
{
    extern bool usehorf;
    extern int nx, nz;
    extern float dx, dz, c_max, fcxhor, fczhor;
    extern const float HOR_EPS;
    extern float *kx, *kz;
    extern float **horfilter;
    // extern fftwf_complex *ft_opt_p_cx, *ft_opt_p_gx, *ft_opt_p_ck, *ft_opt_p_gk;
    // extern fftwf_plan ft_f_opt_p_cx, ft_f_opt_p_gx, ft_i_opt_p_ck, ft_i_opt_p_gk;

    int ix, iz;
    float kx_max, kz_max, kcx1, kcx2, kcz1, kcz2, k1, k2, p, q;
    float *fkx, *fkz;

    if (usehorf) {

        // All-pass and cut-off frequencies in both directions
        kx_max = SF_PI / dx;
        kcx2 = 2 * SF_PI * fcxhor / c_max;
        kcx2 = (kcx2 < kx_max) ? kcx2 : kx_max;
        kcx1 = kcx2 * HOR_EPS;

        kz_max = SF_PI / dz;
        kcz2 = 2 * SF_PI * fczhor / c_max;
        kcz2 = (kcz2 < kz_max) ? kcz2 : kz_max;
        kcz1 = kcz2 * HOR_EPS;

        // Memory allocation
        fkx = sf_floatalloc(nx);
        fkz = sf_floatalloc(nz);
        horfilter = sf_floatalloc2(nz, nx);

        // Generate kx filter
        for (ix = 0; ix < nx; ix++) {
            if (kx[ix] < (-kcx2)) {
                fkx[ix] = 0.;
            }
            else if ((kx[ix] >= (-kcx2) && (kx[ix] < (-kcx1)))) {
                k1 = -kcx1;
                k2 = -kcx2;
                p = SF_PI  / (k2 - k1);
                q = -SF_PI * k1 / (k2 - k1);
                fkx[ix] = .5 * cos(p * kx[ix] + q) + .5;
            }
            else if ((kx[ix] >= -kcx1) && (kx[ix] < kcx1)) {
                fkx[ix] = 1.;                
            }
            else if ((kx[ix] >= kcx1) && (kx[ix] < kcx2)) {
                k1 = kcx1;
                k2 = kcx2;
                p = SF_PI  / (k2 - k1);
                q = -SF_PI * k1 / (k2 - k1);
                fkx[ix] = .5 * cos(p * kx[ix] + q) + .5;
            }
            else {
                fkx[ix] = 0.;
            }
        }

        // Generate kz filter
        for (iz = 0; iz < nz; iz++) {
            if (kz[iz] < (-kcz2)) {
                fkz[iz] = 0.;
            }
            else if ((kz[iz] >= (-kcz2) && (kz[iz] < (-kcz1)))) {
                k1 = -kcz1;
                k2 = -kcz2;
                p = SF_PI  / (k2 - k1);
                q = -SF_PI * k1 / (k2 - k1);
                fkz[iz] = .5 * cos(p * kz[iz] + q) + .5;
            }
            else if ((kz[iz] >= -kcz1) && (kz[iz] < kcz1)) {
                fkz[iz] = 1.;
            }
            else if ((kz[iz] >= kcz1) && (kz[iz] < kcz2)) {
                k1 = kcz1;
                k2 = kcz2;
                p = SF_PI  / (k2 - k1);
                q = -SF_PI * k1 / (k2 - k1);
                fkz[iz] = .5 * cos(p * kz[iz] + q) + .5;
            }
            else {
                fkz[iz] = 0.;
            }
        }

        // Assemble the horizontal (low-pass) filter
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                horfilter[ix][iz] = fkx[ix] * fkz[iz];
            }
        }
        
        // Free memory
        free(fkx); free(fkz);
    }

}