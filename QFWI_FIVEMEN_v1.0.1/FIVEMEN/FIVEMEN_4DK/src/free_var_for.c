/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  free_var_for.c: Free variables (fivemen_for)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>

void free_var_for()
/*< Free variables (fivemen_for) >*/
{
    extern bool lp, snap;
    extern int *ix_rec, *iz_rec, *ix_src, *iz_src;
    extern int **ix_rec_all, **iz_rec_all;
    extern float *ixo_rec, *izo_rec, *ixo_src, *izo_src;
    extern float **ixo_rec_all, **izo_rec_all;
    extern float *pml_x, *pml_z, *pml_x_sgx, *pml_z_sgz, *kx, *kz;
    extern float **rho, **rho_sgx, **rho_sgz, **rho_sgx_inv, **rho_sgz_inv, **gam, **c, **stf, \
                 **k, **kinv, **lpfilter, **syn, **syn_p, \
                 **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz;
    extern float ***beta, ***s_p;
    extern fftwf_complex *ft_rx, *ft_dux, *ft_0x, *ft_2x, *ft_3x, *ft_rk, *ft_duk, *ft_0k, *ft_2k, *ft_3k;
    extern fftwf_plan ft_f_rx, ft_f_dux, ft_i_0k, ft_i_2k, ft_i_3k;

    free(ix_rec); free(iz_rec); free(ix_src); free(iz_src);
    free(ixo_rec); free(izo_rec); free(ixo_src); free(izo_src);
    free(ix_rec_all); free(iz_rec_all);
    free(ixo_rec_all); free(izo_rec_all);
    free(pml_x); free(pml_z); free(pml_x_sgx); free(pml_z_sgz); free(kx); free(kz);
    free(rho); free(rho_sgx); free(rho_sgz); free(rho_sgx_inv); free(rho_sgz_inv); free(gam); free(c); free(stf);
    free(k); free(kinv); free(syn); free(syn_p);
    free(ux_sgx); free(uz_sgz); free(rx); free(rz); free(p); free(dp); free(dux); free(duz);
    free(beta);
    fftwf_free(ft_rx); fftwf_free(ft_dux); fftwf_free(ft_0x); fftwf_free(ft_2x); fftwf_free(ft_3x);
    fftwf_free(ft_rk); fftwf_free(ft_duk); fftwf_free(ft_0k); fftwf_free(ft_2k); fftwf_free(ft_3k);
    fftwf_destroy_plan(ft_f_rx); fftwf_destroy_plan(ft_f_dux); 
    fftwf_destroy_plan(ft_i_0k); fftwf_destroy_plan(ft_i_2k); fftwf_destroy_plan(ft_i_3k);
    if(lp)      free(lpfilter);
    if(snap)    free(s_p);
}
