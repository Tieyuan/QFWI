/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  srcest.c: Estimate source signature
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <math.h>
#include <fd.h>
#include <complex.h>
#include <fftw3.h>

void srcest()
{
    extern int i_src;
    extern int n_rec;
    extern int nt, nt_stf;
    extern float dt;
    extern float srcestdel, srcestkap;
    extern float estfsoff, estfloff;
    extern float *ixo_src, *izo_src;
    extern float *ixo_rec, *izo_rec;
    extern float dx, dz;
    extern float *d_tr, *s_tr, *stf_tr;
    extern int *ietrc_src;
    extern float **estf_src;
    extern float **stf;
    extern float **syn;
    extern float ***dat;
    extern float estfecut, estflcut, estfecuts, estflcuts;

    int it, iw, i_rec;
    float loffset;
    float smax;
    float nd, ns;
    fftwf_complex *u_t, *d_t, *stf_t, *U_w, *D_w, *STF_w, *FU_w, *FD_w;
    fftwf_plan ft_f_u, ft_f_d, ft_f_stf, ft_i_STF;

    // Set up FFT variables
    u_t = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    d_t = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    stf_t = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    U_w = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    D_w = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    STF_w = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    FU_w = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    FD_w = (fftwf_complex*)fftwf_malloc(sizeof(fftwf_complex) * nt);
    ft_f_u = fftwf_plan_dft_1d(nt, u_t, U_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_f_d = fftwf_plan_dft_1d(nt, d_t, D_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_f_stf = fftwf_plan_dft_1d(nt, stf_t, STF_w, FFTW_FORWARD,  FFTW_MEASURE);
    ft_i_STF = fftwf_plan_dft_1d(nt, STF_w, stf_t, FFTW_BACKWARD, FFTW_MEASURE);

    for (iw = 0; iw < nt; iw++) {
	FU_w[iw] = 0.f + 0.f * I;
	FD_w[iw] = 0.f + 0.f * I;
    }
    for (i_rec = 0; i_rec < n_rec; i_rec++) {
	loffset = sqrt(pow((ixo_src[i_src] - ixo_rec[i_rec]) * dx, 2) + pow((izo_src[i_src] - izo_rec[i_rec]) * dz, 2));
        ext_trace(i_rec, nt, dat[i_src], d_tr);
        ext_trace(i_rec, nt, syn, s_tr);
	nd = 0.f;
	ns = 0.f;
        for (it = 0; it < nt; it++) {
            nd += pow(d_tr[it], 2) * dt;
            ns += pow(s_tr[it], 2) * dt;
        }
        nd = sqrt(nd);
        ns = sqrt(ns);
	if (loffset >= estfsoff && loffset <= estfloff){
	   if (nd > 1.e-10f && ns > 1.e-10f){
	   ietrc_src[i_src] += 1;
           for (it = 0; it < nt; it++) {
               u_t[it] = s_tr[it];
               d_t[it] = d_tr[it];
           }
           fftwf_execute(ft_f_u);
           fftwf_execute(ft_f_d);
           for (iw = 0; iw < nt; iw++) {
	       FU_w[iw] += (conj(D_w[iw]) * U_w[iw] * pow(loffset, 2. * srcestkap));
	       FD_w[iw] += (U_w[iw] * conj(U_w[iw]) * pow(loffset, 2. * srcestkap));
	   }
	   }   
	}
    }
    for (it = 0; it < nt; it++) {
        if (it < nt_stf) {
           stf_tr[it] = stf[i_src][it];
	}
	if (it >= nt_stf) {
           stf_tr[it] = 0.f;
	}
    }
    for (it = 0; it < nt; it++) {
        stf_t[it] = stf_tr[it];
    }
    fftwf_execute(ft_f_stf);
    smax = 1.e-10f;
    for (iw = 0; iw < nt; iw++) {
        smax += (float)(cabs(FD_w[iw]) * cabs(FD_w[iw]));
    }
    smax = smax / (float)(nt);
    for (iw = 0; iw < nt; iw++) {
        FD_w[iw] += srcestdel * smax + 0.f * I;
    }
    for (iw = 0; iw < nt; iw++) {
	STF_w[iw] = STF_w[iw] * conj(FU_w[iw] / FD_w[iw]);
    }
    for (iw = 0; iw < (int)(nt / 2); iw++) {
	if ((float)(iw) / ((float)(nt) * dt) <= estfecuts) {
	   STF_w[iw] = 0;
	   STF_w[nt - iw - 1] = 0;
	}
	if ((float)(iw) / ((float)(nt) * dt) > estfecuts && (float)(iw) / ((float)(nt) * dt) < estfecut) {
	   STF_w[iw] = STF_w[iw] * pow((0.5 * (1. - cos(M_PI * ((float)(iw) / ((float)(nt) * dt) - estfecuts) / (estfecut - estfecuts)))), 1);
	   STF_w[nt - iw - 1] = STF_w[nt - iw - 1] * pow((0.5 * (1. - cos(M_PI * ((float)(iw) / ((float)(nt) * dt) - estfecuts) / (estfecut - estfecuts)))), 1);
	}
        if ((float)(iw) / ((float)(nt) * dt) >= estfecut && (float)(iw) / ((float)(nt) * dt) < estflcut) {
	   STF_w[iw] = STF_w[iw];
	   STF_w[nt - iw - 1] = STF_w[nt - iw - 1];
        }
        if ((float)(iw) / ((float)(nt) * dt) >= estflcut && (float)(iw) / ((float)(nt) * dt) < estflcuts) {
	   STF_w[iw] = STF_w[iw] * pow((0.5 * (1. + cos(M_PI * ((float)(iw) / ((float)(nt) * dt) - estflcut) / (estflcuts - estflcut)))), 1);
	   STF_w[nt - iw - 1] = STF_w[nt - iw - 1] * pow((0.5 * (1. + cos(M_PI * ((float)(iw) / ((float)(nt) * dt) - estflcut) / (estflcuts - estflcut)))), 1);
        }
	if ((float)(iw) / ((float)(nt) * dt) >= estflcuts) {
	   STF_w[iw] = 0;
	   STF_w[nt - iw - 1] = 0;
	}
    }
    fftwf_execute(ft_i_STF);
    for (it = 0; it < nt; it++) {
	estf_src[i_src][it] = creal(stf_t[it]) / (float)(nt);
    }

    // Free variables
    fftwf_free(u_t); fftwf_free(d_t); fftwf_free(U_w); fftwf_free(D_w); fftwf_free(stf_t); fftwf_free(STF_w); fftwf_free(FU_w); fftwf_free(FD_w);
    fftwf_destroy_plan(ft_f_u); fftwf_destroy_plan(ft_f_d); fftwf_destroy_plan(ft_f_stf); fftwf_destroy_plan(ft_i_STF);
}
