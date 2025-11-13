/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_fft_ker.c: Set up the fftw variables and plans (fivemen_ker)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/02/2020
--------------------------------------------------------------------------------*/

#include <fftw3.h>

void setup_fft_ker()
/*< Set up the fftw variables and plans (fivemen_ker) >*/
{
    extern int nx, nz;
    extern fftwf_complex *ft_px, *ft_dpx, *ft_l1px, *ft_l3px, *ft_l1dpx, *ft_l2dpx, \
                         *ft_pk, *ft_dpk, *ft_l1pk, *ft_l3pk, *ft_l1dpk, *ft_l2dpk;
    extern fftwf_plan ft_f_px, ft_f_dpx, ft_i_l1pk, ft_i_l3pk, ft_i_l1dpk, ft_i_l2dpk;

    // Setup the FFT variables
    ft_px    = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_dpx   = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l1px  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l3px  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l1dpx = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l2dpx = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);

    ft_pk    = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_dpk   = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l1pk  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l3pk  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l1dpk = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);
    ft_l2dpk = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nx * nz);

    // Setup the FFT plans
    ft_f_px    = fftwf_plan_dft_2d(nx, nz, ft_px,    ft_pk,    FFTW_FORWARD,  FFTW_MEASURE);
    ft_f_dpx   = fftwf_plan_dft_2d(nx, nz, ft_dpx,   ft_dpk,   FFTW_FORWARD,  FFTW_MEASURE);
    ft_i_l1pk  = fftwf_plan_dft_2d(nx, nz, ft_l1pk,  ft_l1px,  FFTW_BACKWARD, FFTW_MEASURE);
    ft_i_l3pk  = fftwf_plan_dft_2d(nx, nz, ft_l3pk,  ft_l3px,  FFTW_BACKWARD, FFTW_MEASURE);
    ft_i_l1dpk = fftwf_plan_dft_2d(nx, nz, ft_l1dpk, ft_l1dpx, FFTW_BACKWARD, FFTW_MEASURE);
    ft_i_l2dpk = fftwf_plan_dft_2d(nx, nz, ft_l2dpk, ft_l2dpx, FFTW_BACKWARD, FFTW_MEASURE);
}