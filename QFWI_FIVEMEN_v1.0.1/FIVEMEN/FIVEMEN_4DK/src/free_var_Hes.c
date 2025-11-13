/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  free_var_Hes.c: Free variables (dev_Hes)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 09/02/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>

void free_var_Hes()
/*< Free variables (dev_Hes) >*/
{
    extern bool lp;
    extern int *ix_rec, *iz_rec, *ix_src, *iz_src;
    extern float *pml_x, *pml_z, *pml_x_sgx, *pml_z_sgz, *kx, *kz, *s_tr, *d_tr, *a_tr;
    extern float **rho, **rho_sgx, **rho_sgz, **rho_sgx_inv, **rho_sgz_inv, **gam, **c, **stf, \
    //              **nuc, **nug, 
                 **k, **kinv, **k2, **k3, **lpfilter, \
                 **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz, \
                 **d2pdt2, **Pp, \
                 **syn, **src_a, **src_a_p, **syn_p, \
                 **rec_srt_coef, \
                 **nuc, **nug, **Hnu_c, **Hnu_g;
    //              **Hnu_c_src, **Hnu_g_src, **Hnu_c_bat, **Hnu_g_bat, **Hnu_c, **Hnu_g;
    extern float ***dat, ***beta, ***c_dLdm, ***c_dLdma, ***c_d2Ldm2, ***s_p, ***s_q, ***s_mu1, ***s_mu2, \
                 ***src_2f, ***src_2f_p, ***src_2a, ***src_2a_p;
    extern fftwf_complex *ft_rx, *ft_dux, *ft_0x, *ft_2x, *ft_3x, *ft_rk, *ft_duk, *ft_0k, *ft_2k, *ft_3k, \
                         *ft_px, *ft_dpx, *ft_l1px, *ft_l3px, *ft_l1dpx, *ft_l2dpx, \
                         *ft_pk, *ft_dpk, *ft_l1pk, *ft_l3pk, *ft_l1dpk, *ft_l2dpk;
    extern fftwf_plan ft_f_rx, ft_f_dux, ft_i_0k, ft_i_2k, ft_i_3k, \
                      ft_f_px, ft_f_dpx, ft_i_l1pk, ft_i_l3pk, ft_i_l1dpk, ft_i_l2dpk;

    free(ix_rec); free(iz_rec); free(ix_src); free(iz_src);
    free(pml_x); free(pml_z); free(pml_x_sgx); free(pml_z_sgz); free(kx); free(kz); free(s_tr); free(d_tr); free(a_tr);
    free(rho); free(rho_sgx); free(rho_sgz); free(rho_sgx_inv); free(rho_sgz_inv); free(gam); free(c); free(stf);
    // free(nuc); free(nug); 
    free(k); free(kinv); free(k2); free(k3);
    free(ux_sgx); free(uz_sgz); free(rx); free(rz); free(p); free(dp); free(dux); free(duz);
    free(d2pdt2); free(Pp);
    free(syn); free(src_a); free(src_a_p); free(syn_p);
    free(rec_srt_coef);
    free(nuc); free(nug); free(Hnu_c); free(Hnu_g);
    // free(Hnu_c_src); free(Hnu_g_src); free(Hnu_c_bat); free(Hnu_g_bat); free(Hnu_c); free(Hnu_g);
    free(dat); free(beta); 
    free(c_dLdm); free(c_dLdma); free(c_d2Ldm2); free(s_p); free(s_q); free(s_mu1); free(s_mu2);
    free(src_2f); free(src_2f_p); free(src_2a); free(src_2a_p);

    fftwf_free(ft_rx); fftwf_free(ft_dux); fftwf_free(ft_0x); fftwf_free(ft_2x); fftwf_free(ft_3x);
    fftwf_free(ft_rk); fftwf_free(ft_duk); fftwf_free(ft_0k); fftwf_free(ft_2k); fftwf_free(ft_3k);
    fftwf_free(ft_px); fftwf_free(ft_dpx); fftwf_free(ft_l1px); fftwf_free(ft_l3px); fftwf_free(ft_l1dpx); fftwf_free(ft_l2dpx);
    fftwf_free(ft_pk); fftwf_free(ft_dpk); fftwf_free(ft_l1pk); fftwf_free(ft_l3pk); fftwf_free(ft_l1dpk); fftwf_free(ft_l2dpk);
    fftwf_destroy_plan(ft_f_rx); fftwf_destroy_plan(ft_f_dux); 
    fftwf_destroy_plan(ft_i_0k); fftwf_destroy_plan(ft_i_2k); fftwf_destroy_plan(ft_i_3k);
    fftwf_destroy_plan(ft_f_px); fftwf_destroy_plan(ft_f_dpx);
    fftwf_destroy_plan(ft_i_l1pk); fftwf_destroy_plan(ft_i_l3pk);
    fftwf_destroy_plan(ft_i_l1dpk); fftwf_destroy_plan(ft_i_l2dpk);

    if(lp)      free(lpfilter);
}
