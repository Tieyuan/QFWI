/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  J_traveltime.c: Traveltime objective function between two traces
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/11/2020
--------------------------------------------------------------------------------*/

#include <math.h>
#include <fd.h>
#include <complex.h>
#include <fftw3.h>

void J_traveltime(int nt, int r_int, float dt, float *u, float *d, float *J)
/*< Traveltime objective function between two traces >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt: number of time steps
     *      r_int: interpolation rate (new sampling rate / original sampling rate)
     *      dt: time interval
     *      u:  synthetic trace
     *      d:  data trace
     *  Output
     *      J: objective function
     * 
     *  Theory:
     *      J = dT ^ 2 / 2
     *      dT = argmax(tau, r(tau))
     *      r(tau) = integral(u(t) * d(t - tau), dt)
    ----------------------------------------------------------------------------*/

    int it, iw, nt_int, im;
    float cc_max, delta_T;
    float *d_int, *u_int;
    fftwf_complex *u_t, *d_t, *U_w, *D_w;
    fftwf_plan ft_f_u, ft_f_d, ft_i_R;
    
    // Data and synthetic interpolation
    nt_int = (nt - 1) * r_int + 1;          // Number of time steps after interpolation
    u_int = sf_floatalloc(nt_int);          // Memory allocation for interpolated synthetic
    d_int = sf_floatalloc(nt_int);          // Memory allocation for interpolated data
    interp_trace(nt, r_int, d, d_int);      // Interpolate data
    interp_trace(nt, r_int, u, u_int);      // Interpolate synthetic

    // Set up FFT variables
    u_t = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt_int);     // u(t) | r(t)
    d_t = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt_int);
    U_w = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt_int);     // U(w) | R(w)
    D_w = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt_int);

    ft_f_u = fftwf_plan_dft_1d(nt_int, u_t, U_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_f_d = fftwf_plan_dft_1d(nt_int, d_t, D_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_i_R = fftwf_plan_dft_1d(nt_int, U_w, u_t, FFTW_BACKWARD, FFTW_MEASURE);

    // Compute cross-correlation in the frequency domain
    for (it = 0; it < nt_int; it++) {
        u_t[it] = u_int[it];
        d_t[it] = d_int[it];
    }
    fftwf_execute(ft_f_u);
    fftwf_execute(ft_f_d);
    for (iw = 0; iw < nt_int; iw++) {
        U_w[iw] = U_w[iw] * conj(D_w[iw]);
    }
    fftwf_execute(ft_i_R);

    // Find the lag time corresponding to the largest correlation
    im = 0;
    cc_max = 0;
    for (it = 0; it < nt_int; it++) {
        if (creal(u_t[it]) > cc_max) {
            cc_max = creal(u_t[it]);
            im = it;
        }
    }

    if (im < (float)nt_int / 2) {
        delta_T = im * (dt / (float)r_int);
    }
    else {
        delta_T = -(nt_int - im) * (dt / (float)r_int);
    }

    // Compute the objective function
    *J = pow(delta_T, 2) / 2;

    // Free variables
    free(u_int); free(d_int);
    fftwf_free(u_t); fftwf_free(d_t); fftwf_free(U_w); fftwf_free(D_w);
    fftwf_destroy_plan(ft_f_u); fftwf_destroy_plan(ft_f_d); fftwf_destroy_plan(ft_i_R);
}