/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  globvar.h: global variable declarations
 * 
 *  Copyright (C) 2019 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/

/* Constants */
const float PML_ALPHA = 2.;     // PML coefficient
const float LP_ALPHA = .5;      // Low-pass Tukey filter coefficient
const float HOR_EPS = .5;       // Horizontal (low-pass) filter coefficient
const float c_min = 1.;         // minimum velocity value (for trimming)
const float gam_min = 1e-5;    // minimum gamma value (for trimming)

/* MPI variables */
int n_proc, pid;
double tb, te;

/* OpenMP variables */
int n_th;

/* MISC variables */
bool verb, prog;

/* I/O files */
sf_file F_c0_m, F_rho, F_Q, F_src, F_rec, F_stf, F_estf, F_seis, F_snap, F_dat, F_dmask, F_gmask, F_PC, F_PCil, F_Kc, F_Kg, F_nuc, F_nug, F_Hnuc, F_Hnug, \
        F_Hc, F_Hg, F_syn, F_J, F_HKc, F_HKg, F_deltac, F_deltag, F_Hdc, F_Hdg, F_c0f, F_Qf, F_Hescc, F_Hesgc, F_Hescg, F_Hesgg, F_img;
char bdir[100];

/* Media variables */
int n_pml, nx0, nz0, nx, nz;
float f0, f0_m, dx, dz, ox0, oz0, ox, oz, c_max;
float *pml_x, *pml_z, *pml_x_sgx, *pml_z_sgz;
float **rho, **rho_sgx, **rho_sgz, **rho_sgx_inv, **rho_sgz_inv, **gam, **c, **nuc, **nug;
float ***beta;
sf_axis ax0, az0;

/* Wavenumber space and FFT variables */
float ft_scale, fc;
float *kx, *kz;
float **k, **kinv, **k2, **k3, **lpfilter;
fftwf_complex *ft_rx, *ft_dux, *ft_0x, *ft_2x, *ft_3x, *ft_rk, *ft_duk, *ft_0k, *ft_2k, *ft_3k, \
              *ft_px, *ft_dpx, *ft_l1px, *ft_l3px, *ft_l1dpx, *ft_l2dpx, \
              *ft_pk, *ft_dpk, *ft_l1pk, *ft_l3pk, *ft_l1dpk, *ft_l2dpk;
fftwf_plan ft_f_rx, ft_f_dux, ft_i_0k, ft_i_2k, ft_i_3k, \
           ft_f_px, ft_f_dpx, ft_i_l1pk, ft_i_l3pk, ft_i_l1dpk, ft_i_l2dpk;

/* Receiver variables */
int n_rec;
int *ix_rec, *iz_rec;
float *ixo_rec, *izo_rec;
int **ix_rec_all, **iz_rec_all;
float **ixo_rec_all, **izo_rec_all;
float ***rkwsx, ***rkwsz;
int geot;

/* Source variables */
int i_src, n_src, nt_stf, n_estiter;
int *ix_src, *iz_src;
int *ietrc_src, *ietrc;
float *ixo_src, *izo_src;
float **skwsx, **skwsz;
float **stf, **estf_src, **estf, **ostf, *asstf;
float estfsoff, estfloff, estecut, estlcut, estecuts, estlcuts;
float estfecut, estflcut, estfecuts, estflcuts;
float srcestdel, srcestkap;
float *nstfcoeff;
bool useestf;

/* Simulation variables */
bool lp;
int it, nt, n_batch, i_giter;
float dt, t_max, swp, swa;

/* Wavefield state variables */
float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz;
float **d2pdt2, **Pp, **Ppc, **Ppg;
float ***s_p, ***s_q, ***s_mu1, ***s_mu2, ****s_ker;

/* Data variables */
float ***dat;

/* Measurement variables */
bool usedmask, usegmask;
int obj, r_int, nt_int;
float J, J_src;
float *s_tr, *d_tr, *a_tr, *stf_tr, *s_int, *d_int, *cc_int;
float ***dmask;

/* Artificial source variables */
float **src_a, **src_a_p, **src_2, **src_2_dfpdt, **src_2_p;
float ***src_2f, ***src_2f_p, ***src_2a, ***src_2a_p;

/* Interaction variables */
float ***c_dLdm, ***c_dLdma, ***c_d2Ldm2;

/* Frechet kernel variables */
bool Qcom, domker;
float **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g, **gmask;
float **h_c_src, **h_g_src, **h_c_bat, **h_g_bat, **h_c, **h_g;
float eps1, eps2, s1PC, s2PC, depthsw;

/* Reverse-time migration (RTM) varaibles */
float **img_src, **img_bat, **img;

/* Hessian-vecotr product variables */
float **Hnu_c_src, **Hnu_g_src, **Hnu_c_bat, **Hnu_g_bat, **Hnu_c, **Hnu_g;
float **H2_cc_src, **H2_cg_src, **H2_gg_src, **H2_cc_bat, **H2_cg_bat, **H2_gg_bat, **H2_cc, **H2_cg, **H2_gg;

/* SRT variables */
bool srt;
int nrx_srt_src, nrz_srt_src, x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src;
float c_ref_src, c_ref_rec, sig_srt_ratio, r_srt_ratio, sig_srt_src;
float **rec_srt_coef;
float ***rec_srt_coef_all;

/* Finite difference validation variables */
float fdpertc, fdpertg;
float *gather_buffer;

/* Output variables (forward) */
bool snap;
int nsdt, nt_snap;
float **syn, **synmu2, **syn_p;

/* Parameter scaling variables */
bool mscale;
float c0m_u, c0m_l, Q_u, Q_l, c_a, c_d, g_a, g_d;

/* Inversion variables */
bool upc, upg, usePC, useP4H, usePCil, usesmo, usehorf, oip, earstop, converged;
int iter_max, i_opt, m_lbfgs, i_ls, opt_j, nrx_gf, nrz_gf, nrx_gf_g, nrz_gf_g, nJ;
float lspertc, lspertg, dc_max, dg_max, alpha_c, alpha_g, dc_tol, dg_tol, J_tol, mJ0, opt_delta0, opt_delta1, i_sigma_x, i_sigma_z, fcxhor, fczhor, fdc_max, fdg_max;
float *c_ls_src, *c_ls_bat, *c_ls, *opt_r, *opt_a, *Jlist;
float **ds_pertc, **ds_pertg, **dz_pertc, **dz_pertg, **c_bak, **gam_bak, \
      **opt_p_c, **opt_p_g, **opt_y_c, **opt_y_g, **opt_g0_c, **opt_g0_g, **opt_q_c, **opt_q_g, \
      **opt_dg_c, **opt_dg_g, **opt_dm_c, **opt_dm_g, **gf, **gf_g, **horfilter;
float ***bufs, ***bufz, ***buf3p, ***PC, ***PCil, ***opt_ss_c, ***opt_ss_g, ***opt_yy_c, ***opt_yy_g;
// fftwf_complex *ft_opt_p_cx, *ft_opt_p_gx, *ft_opt_p_ck, *ft_opt_p_gk;
// fftwf_plan ft_f_opt_p_cx, ft_f_opt_p_gx, ft_i_opt_p_ck, ft_i_opt_p_gk;

/* Inner loop variables */
bool gnh, ilconverged;
int iter_il, il_max;
float cg_delta0, cg_delta1;
float **delta_c, **delta_g, **cg_r_c, **cg_r_g, **cg_y_c, **cg_y_g, **cg_p_c, **cg_p_g, \
      **xi_c_src, **xi_g_src, **xi_c_bat, **xi_g_bat, **xi_c, **xi_g;
float ****bufp, ****bufq;

/* Explicit Hessian matrix computation */
float nuc_Hes, nug_Hes;
