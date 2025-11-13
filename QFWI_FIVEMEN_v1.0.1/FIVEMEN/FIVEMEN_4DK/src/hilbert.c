/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  hilbert.c: Hilbert transform of a time series
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/12/2020
--------------------------------------------------------------------------------*/

#include <math.h>
#include <fd.h>
#include <complex.h>
#include <fftw3.h>

void hilbert(int nt, float dt, float *u, float *Hu)
/*< Hilbert transform of a time series >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt: number of time steps
     *      dt: time interval
     *      u:  time series
     *  Output
     *      Hu: Hilbert transform
     * 
     *  Theory:
     *      F(Hu) = sig_H(w) * U(w)
     *      sig_H = i, w < 0; 0, w = 0; -i, w > 0
    ----------------------------------------------------------------------------*/

    int it, iw;
    float *fa;
    fftwf_complex *u_t, *U_w;
    fftwf_plan ft_f_u, ft_i_HU;

    // Memory allocation
    fa = sf_floatalloc(nt);

    // Set up FFT variables
    setup_f_axis(nt, dt, fa);
    u_t  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);    // u(t) | Hu(t)
    U_w  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);    // U(w) | HU(w)
    ft_f_u  = fftwf_plan_dft_1d(nt, u_t,  U_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_i_HU = fftwf_plan_dft_1d(nt, U_w,  u_t, FFTW_BACKWARD, FFTW_MEASURE);

    // Hilbert transform in the frequency domain
    for (it = 0; it < nt; it++) {
        u_t[it] = u[it];
    }
    fftwf_execute(ft_f_u);
    for (iw = 0; iw < nt; iw++) {
        U_w[iw] = U_w[iw] * (I * (fa[iw] < 0) + 0 * (fa[iw] == 0) + (-I) * (fa[iw] > 0));
    }
    fftwf_execute(ft_i_HU);
    for (it = 0; it < nt; it++) {
        Hu[it] = creal(u_t[it]) / nt;
    }

    // Free variables
    free(fa);
    fftwf_free(u_t); fftwf_free(U_w); 
    fftwf_destroy_plan(ft_f_u); fftwf_destroy_plan(ft_i_HU);
}