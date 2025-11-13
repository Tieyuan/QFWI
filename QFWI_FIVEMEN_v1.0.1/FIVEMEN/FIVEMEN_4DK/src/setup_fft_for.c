/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_fft_for.c: Set up the fftw variables and plans (fivemen_for)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/

#include <fftw3.h>

void setup_fft_for()
/*< Set up the fftw variables and plans (fivemen_for) >*/
{
    extern int nx, nz;
    extern float ft_scale;
    extern fftwf_complex *ft_rx, *ft_dux, *ft_0x, *ft_2x, *ft_3x, *ft_rk, *ft_duk, *ft_0k, *ft_2k, *ft_3k;
    extern fftwf_plan ft_f_rx, ft_f_dux, ft_i_0k, ft_i_2k, ft_i_3k;

    // Setup the FFT variables
    ft_rx  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_dux = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_rk  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_duk = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_0k  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_2k  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_3k  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_0x  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_2x  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_3x  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);

    // Setup the FFT plans
    ft_f_rx  = fftwf_plan_dft_2d(nx, nz, ft_rx,  ft_rk,  FFTW_FORWARD,  FFTW_MEASURE);
    ft_f_dux = fftwf_plan_dft_2d(nx, nz, ft_dux, ft_duk, FFTW_FORWARD,  FFTW_MEASURE);
    ft_i_0k  = fftwf_plan_dft_2d(nx, nz, ft_0k,  ft_0x,  FFTW_BACKWARD, FFTW_MEASURE);
    ft_i_2k  = fftwf_plan_dft_2d(nx, nz, ft_2k,  ft_2x,  FFTW_BACKWARD, FFTW_MEASURE);
    ft_i_3k  = fftwf_plan_dft_2d(nx, nz, ft_3k,  ft_3x,  FFTW_BACKWARD, FFTW_MEASURE);

    ft_scale = nx * nz;
}