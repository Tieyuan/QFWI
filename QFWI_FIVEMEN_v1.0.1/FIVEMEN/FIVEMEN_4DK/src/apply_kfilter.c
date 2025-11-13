/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  apply_kfilter.c: Apply horizontal (low-pass k-domain) filter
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

void apply_kfilter(int nx, int nz, float **filter, float **K, float **Kf)
/*< Apply horizontal (low-pass k-domain) filter >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nx:     number of grid points (x-direction) of the model to be smoothed
     *      nz:     number of grid points (z-direction) of the model to be smoothed
     *      filter: Wavenumber-domain filter
     *      K:      model to be filtered
     *  Output
     *      Kf:     filtered model
    ----------------------------------------------------------------------------*/

    int ix, iz;
    float ft_scale;
    fftwf_complex *ft_Kx, *ft_Kk;
    fftwf_plan ft_f, ft_i;

    ft_scale = nx * nz;     // FFT invariance coefficient
    
    // Memory allocation
    ft_Kx = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_Kk = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);

    // FFT Plan
    ft_f = fftwf_plan_dft_2d(nx, nz, ft_Kx, ft_Kk, FFTW_FORWARD,  FFTW_MEASURE);
    ft_i = fftwf_plan_dft_2d(nx, nz, ft_Kk, ft_Kx, FFTW_BACKWARD, FFTW_MEASURE);

    // Register FFT variable
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            ft_Kx[iz + nz * ix] = K[ix][iz];
        }
    }

    // Forward FFT
    fftwf_execute(ft_f);

    // Apply k-domain filter
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            ft_Kk[iz + nz * ix] = ft_Kk[iz + nz * ix] * filter[ix][iz];
        }
    }

    // Inverse FFT
    fftwf_execute(ft_i);

    // Register the filtered model
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            Kf[ix][iz] = creal(ft_Kx[iz + nz * ix]) / ft_scale;
        }
    }

    // Free variables
    fftwf_free(ft_Kx);
    fftwf_free(ft_Kk);
    fftwf_destroy_plan(ft_f);
    fftwf_destroy_plan(ft_i);
}