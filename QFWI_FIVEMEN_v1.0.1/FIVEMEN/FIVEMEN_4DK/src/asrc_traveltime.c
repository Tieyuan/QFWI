/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  asrc_traveltime.c: Adjoint source (dJ / du) for the traveltime objective function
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

void asrc_traveltime(int nt, int r_int, float dt, float *u, float *d, float *asrc)
/*< Adjoint source (dJ / du) for the traveltime objective function >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt:   number of time steps
     *      r_int: interpolation rate (new sampling rate / original sampling rate)
     *      dt:   time interval
     *      u:    synthetic trace
     *      d:    data trace
     *  Output
     *      asrc: adjoint source
     * 
     *  Theory:
     *      dJ / du = -dT * d'(t-dT) / integral(u'(t) * d'(t-dT), dt)   (before time reversal)
     *      dT = argmax(tau, r(tau))
     *      r(tau) = integral(u(t) * d(t - tau), dt)
    ----------------------------------------------------------------------------*/

    int it, iw;
    float J, delta_T, denom;
    float *fa;
    fftwf_complex *u_t, *d_t, *U_w, *D_w;
    fftwf_plan ft_f_u, ft_f_d, ft_i_UP, ft_i_DP;

    // Memory allocation
    fa = sf_floatalloc(nt);

    // Compute lag time dT
    J_traveltime(nt, r_int, dt, u, d, &J);
    delta_T = sqrt(J * 2);

    // Set up FFT variables
    setup_f_axis(nt, dt, fa);

    u_t  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);    // u(t) | u'(t)
    d_t  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);    // d(t) | d'(t-dT)
    U_w  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);    // U(w) | F{u'(t)}
    D_w  = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);    // D(w) | F{d'(t-dT)}

    ft_f_u  = fftwf_plan_dft_1d(nt, u_t, U_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_f_d  = fftwf_plan_dft_1d(nt, d_t, D_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_i_UP = fftwf_plan_dft_1d(nt, U_w, u_t, FFTW_BACKWARD, FFTW_MEASURE);
    ft_i_DP = fftwf_plan_dft_1d(nt, D_w, d_t, FFTW_BACKWARD, FFTW_MEASURE);

    // Compute u'(t) and d'(t-dT) in the frequency domain
    for (it = 0; it < nt; it++) {
        u_t[it] = u[it];
        d_t[it] = d[it];
    }
    fftwf_execute(ft_f_u);
    fftwf_execute(ft_f_d);
    for (iw = 0; iw < nt; iw++) {
        U_w[iw] = U_w[iw] * I * 2 * SF_PI * fa[iw];
        D_w[iw] = D_w[iw] * I * 2 * SF_PI * fa[iw] * cexp(-I * 2 * SF_PI * fa[iw] * delta_T);
    }
    fftwf_execute(ft_i_UP);
    fftwf_execute(ft_i_DP);

    // Compute the denominator integral
    denom = 0.;
    for (it = 0; it < nt; it++) {
        denom += creal(u_t[it]) / nt * creal(d_t[it]) / nt * dt;
    }

    // Assemble the adjoint source
    for (it = 0; it < nt; it++) {
        if (denom == 0) {
            asrc[nt - it - 1] = 0.;
        } else {
            asrc[nt - it -1] = -delta_T * creal(d_t[it]) / nt / denom;
        }
    }

    // Free variables
    free(fa);
    fftwf_free(u_t); fftwf_free(d_t);
    fftwf_free(U_w); fftwf_free(D_w);
    fftwf_destroy_plan(ft_f_u);  fftwf_destroy_plan(ft_f_d);
    fftwf_destroy_plan(ft_i_UP); fftwf_destroy_plan(ft_i_DP);
}