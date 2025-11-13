/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  free_var_gbi_lm.c: Free variables (fivemen_gbi_lm)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/19/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>

void free_var_gbi_lm()
/*< Free variables (fivemen_gbi_lm) >*/
{
    extern bool usedmask, usegmask;
    extern int *ix_rec, *iz_rec, *ix_src, *iz_src;
    extern int **ix_rec_all, **iz_rec_all;
    extern float *pml_x, *pml_z, *pml_x_sgx, *pml_z_sgz, *kx, *kz, \
                 *s_tr, *d_tr, *a_tr, *c_ls_src, *c_ls_bat, *c_ls, *Jlist;
    extern float **rho, **rho_sgx, **rho_sgz, **rho_sgx_inv, **rho_sgz_inv, **gam, **c, **stf, \
                 **k, **kinv, **k2, **k3, **lpfilter, \
                 **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz, **d2pdt2, **Pp, **Ppc, **Ppg, \
                 **syn, **src_a, **src_a_p, **syn_p, \
                 **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g, \
                 **rec_srt_coef, **ds_pertc, **ds_pertg, **dz_pertc, **dz_pertg, **gmask, **c_bak, **gam_bak;
    extern float ***dat, ***beta, ***c_dLdm, ***bufs, ***bufz, ***buf3p, ***dmask, ***rec_srt_coef_all;
    extern fftwf_complex *ft_rx, *ft_dux, *ft_0x, *ft_2x, *ft_3x, *ft_rk, *ft_duk, *ft_0k, *ft_2k, *ft_3k, \
                         *ft_px, *ft_dpx, *ft_l1px, *ft_l3px, *ft_l1dpx, *ft_l2dpx, \
                         *ft_pk, *ft_dpk, *ft_l1pk, *ft_l3pk, *ft_l1dpk, *ft_l2dpk;
    extern fftwf_plan ft_f_rx, ft_f_dux, ft_i_0k, ft_i_2k, ft_i_3k, \
                      ft_f_px, ft_f_dpx, ft_i_l1pk, ft_i_l3pk, ft_i_l1dpk, ft_i_l2dpk;

    free(ix_rec); free(iz_rec); free(ix_src); free(iz_src);
    free(ix_rec_all); free(iz_rec_all);
    free(pml_x); free(pml_z); free(pml_x_sgx); free(pml_z_sgz); free(kx); free(kz);
    free(s_tr); free(d_tr); free(a_tr); free(c_ls_src); free(c_ls_bat); free(c_ls); free(Jlist);
    free(rho); free(rho_sgx); free(rho_sgz); free(rho_sgx_inv); free(rho_sgz_inv); free(gam); free(c); free(stf);
    free(k); free(kinv); free(k2); free(k3); free(lpfilter);
    free(ux_sgx); free(uz_sgz); free(rx); free(rz); free(p); free(dp); free(dux); free(duz); free(d2pdt2); free(Pp); free(Ppc); free(Ppg);
    free(syn); free(src_a); free(src_a_p); free(syn_p);
    free(g_c_src); free(g_g_src); free(g_c_bat); free(g_g_bat); free(g_c); free(g_g);
    free(rec_srt_coef); free(ds_pertc); free(ds_pertg); free(dz_pertc); free(dz_pertg); free(c_bak); free(gam_bak);
    free(dat); free(beta); free(c_dLdm); free(bufs); free(bufz); free(buf3p); free(rec_srt_coef_all);
    if (usedmask)   free(dmask);
    if (usegmask)   free(gmask);

    fftwf_free(ft_rx); fftwf_free(ft_dux); fftwf_free(ft_0x); fftwf_free(ft_2x); fftwf_free(ft_3x);
    fftwf_free(ft_rk); fftwf_free(ft_duk); fftwf_free(ft_0k); fftwf_free(ft_2k); fftwf_free(ft_3k);
    fftwf_free(ft_px); fftwf_free(ft_dpx); fftwf_free(ft_l1px); fftwf_free(ft_l3px); fftwf_free(ft_l1dpx); fftwf_free(ft_l2dpx);
    fftwf_free(ft_pk); fftwf_free(ft_dpk); fftwf_free(ft_l1pk); fftwf_free(ft_l3pk); fftwf_free(ft_l1dpk); fftwf_free(ft_l2dpk);

    fftwf_destroy_plan(ft_f_rx); fftwf_destroy_plan(ft_f_dux); 
    fftwf_destroy_plan(ft_i_0k); fftwf_destroy_plan(ft_i_2k); fftwf_destroy_plan(ft_i_3k);
    fftwf_destroy_plan(ft_f_px); fftwf_destroy_plan(ft_f_dpx);
    fftwf_destroy_plan(ft_i_l1pk); fftwf_destroy_plan(ft_i_l3pk);
    fftwf_destroy_plan(ft_i_l1dpk); fftwf_destroy_plan(ft_i_l2dpk);
}
