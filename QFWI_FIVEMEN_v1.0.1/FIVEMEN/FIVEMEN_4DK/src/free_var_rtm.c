/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  free_var_for.c: Free variables (fivemen_rtm)
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>

void free_var_rtm()
/*< Free variables (fivemen_rtm) >*/
{
    extern bool usedmask, usegmask;
    extern int *ix_rec, *iz_rec, *ix_src, *iz_src;
    extern int **ix_rec_all, **iz_rec_all;
    extern float *pml_x, *pml_z, *pml_x_sgx, *pml_z_sgz, *kx, *kz, \
                 *s_tr, *d_tr, *a_tr;
    extern float **rho, **rho_sgx, **rho_sgz, **rho_sgx_inv, **rho_sgz_inv, **gam, **c, **stf, \
                 **k, **kinv, **k2, **k3, **lpfilter, \
                 **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz, \
                 **src_a, **src_a_p, \
                 **img_src, **img_bat, **img, **gmask;
    extern float ***beta, ***dat, ***s_p, ***s_q, ***dmask;
    extern fftwf_complex *ft_rx, *ft_dux, *ft_0x, *ft_2x, *ft_3x, *ft_rk, *ft_duk, *ft_0k, *ft_2k, *ft_3k;
    extern fftwf_plan ft_f_rx, ft_f_dux, ft_i_0k, ft_i_2k, ft_i_3k;

    free(ix_rec); free(iz_rec); free(ix_src); free(iz_src);
    free(ix_rec_all); free(iz_rec_all);
    free(pml_x); free(pml_z); free(pml_x_sgx); free(pml_z_sgz); free(kx); free(kz); 
    free(s_tr); free(d_tr); free(a_tr);
    free(rho); free(rho_sgx); free(rho_sgz); free(rho_sgx_inv); free(rho_sgz_inv); free(gam); free(c); free(stf);
    free(k); free(kinv); free(k2); free(k3); free(lpfilter);
    free(ux_sgx); free(uz_sgz); free(rx); free(rz); free(p); free(dp); free(dux); free(duz);
    free(src_a); free(src_a_p);
    free(img_src); free(img_bat); free(img);
    free(beta); free(dat); free(s_p); free(s_q); 
    if (usedmask)   free(dmask);
    if (usegmask)   free(gmask);

    fftwf_free(ft_rx); fftwf_free(ft_dux); fftwf_free(ft_0x); fftwf_free(ft_2x); fftwf_free(ft_3x);
    fftwf_free(ft_rk); fftwf_free(ft_duk); fftwf_free(ft_0k); fftwf_free(ft_2k); fftwf_free(ft_3k);

    fftwf_destroy_plan(ft_f_rx); fftwf_destroy_plan(ft_f_dux); 
    fftwf_destroy_plan(ft_i_0k); fftwf_destroy_plan(ft_i_2k); fftwf_destroy_plan(ft_i_3k);
}