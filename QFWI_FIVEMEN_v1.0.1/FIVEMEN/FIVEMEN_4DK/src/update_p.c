/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  update_p.c: Update the acoustic pressure from acoustic density (rx & rz) 
 *              and divergence of the particle velocity (ux & uz)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>

void update_p()
/*< Update the acoustic pressure >*/
{
    /*----------------------------------------------------------------------------
     *  Reference:
     *      Xing, G., & Zhu, T. (2019). Modeling frequency‐independent Q 
     *      viscoacoustic wave propagation in heterogeneous media. 
     *      Journal of Geophysical Research: Solid Earth.
     *      Equation (13)
    ----------------------------------------------------------------------------*/

    extern bool lp;
    extern int nx, nz;
    extern float dx, dz, ft_scale, swp, swa;
    extern float **rx, **rz, **dux, **duz, **p, **rho, **k, **kinv, **lpfilter;
    extern float ***beta;
    extern fftwf_complex *ft_rx, *ft_dux, *ft_0x, *ft_2x, *ft_3x, *ft_rk, *ft_duk, *ft_0k, *ft_2k, *ft_3k;
    extern fftwf_plan ft_f_rx, ft_f_dux, ft_i_0k, ft_i_2k, ft_i_3k;
    int ix, iz;

    // (rx + rz) in space domain
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            ft_rx[iz + nz * ix] = (rx[ix][iz] + rz[ix][iz]);
        }
    }

    // (duxdx + duzdz) in space domain
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            ft_dux[iz + nz * ix] = dux[ix][iz] / dx + duz[ix][iz] / dz;
        }
    }

    // Forward FFT
    fftwf_execute(ft_f_rx);
    fftwf_execute(ft_f_dux);

    // Manipulation of the #0, #2 and #3 term in the wave equation
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            ft_0k[iz + nz * ix] = kinv[ix][iz] * ft_rk[iz + nz * ix];
            ft_2k[iz + nz * ix] = k[ix][iz]    * ft_rk[iz + nz * ix];
            ft_3k[iz + nz * ix] = kinv[ix][iz] * ft_duk[iz + nz * ix];
        }
    }

    // Low-pass filter to mitigate high-frequency noise
    if (lp) {
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                ft_0k[iz + nz * ix] *= lpfilter[ix][iz];
                ft_2k[iz + nz * ix] *= lpfilter[ix][iz];
                ft_3k[iz + nz * ix] *= lpfilter[ix][iz];
            }
        }
    }

    // Backward FFT
    fftwf_execute(ft_i_0k);
    fftwf_execute(ft_i_2k);
    fftwf_execute(ft_i_3k);

    // Update p
    #pragma omp parallel for private(ix, iz)
    for (iz = 0; iz < nz; iz++) {
        for (ix = 0; ix < nx; ix++) {
            p[ix][iz] = beta[ix][iz][0] * creal(ft_0x[iz + nz * ix]) / ft_scale * swp + \
                        beta[ix][iz][1] * creal(ft_rx[iz + nz * ix]) + \
                        beta[ix][iz][2] * creal(ft_2x[iz + nz * ix]) / ft_scale * swp - \
                        beta[ix][iz][3] * creal(ft_3x[iz + nz * ix]) / ft_scale * rho[ix][iz] * swa - \
                        beta[ix][iz][4] * creal(ft_dux[iz + nz * ix]) * rho[ix][iz] * swa;
        }
    }    
}