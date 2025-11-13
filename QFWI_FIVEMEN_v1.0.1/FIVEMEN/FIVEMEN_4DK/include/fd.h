/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  fd.h: Header file for function declarations
 * 
 *  Copyright (C) 2019 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/04/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>
#include <stdio.h>

void add_adj_src();

void add_blank_sponge(int nx0, int nz0, int n_pml, float **v_in, float **v);

void add_for_src();

void add_inf_sponge(int nx0, int nz0, int n_pml, float **v_in, float **v);

void add_sponge(int nx0, int nz0, int n_pml, float **v_in, float **v);

void add_sn_src(float **fp);

void add_wf_src(float ***fp);

void alloc_wfvar_deliv_fdk();

void alloc_wfvar_deliv_fdp();

void alloc_wfvar_deliv_for();

void alloc_wfvar_deliv_gbi();

void alloc_wfvar_deliv_gbi_lm();

void alloc_wfvar_deliv_hbi();

void alloc_wfvar_deliv_hbi_lm();

void alloc_wfvar_deliv_Hes();

void alloc_wfvar_deliv_Hnu();

void alloc_wfvar_deliv_ker();

void alloc_wfvar_deliv_rtm();

void apply_gf_smoothing(int nrx_gf, int nrz_gf, int nx, int nz, float **gf, float **m, float **ms);

void apply_kfilter(int nx, int nz, float **filter, float **K, float **Kf);

void apply_srt_K(float **K);

void apply_srt_src_mat(int x1, int x2, int z1, int z2, int ix_src, int iz_src, \
                       float dx, float dz, float sig, float **w);

void apply_srt_src_vec(int x1, int x2, int z1, int z2, int ix_src, int iz_src, int nz, \
                       float dx, float dz, float sig, fftwf_complex *w);

void asrc_amplitude(int nt, float dt, float *u, float *d, float *asrc);

void asrc_envelope(int nt, float dt, float *u, float *d, float *asrc);

void asrc_rtm(int nt, float *d, float *asrc);

void asrc_traveltime(int nt, int r_int, float dt, float *u, float *d, float *asrc);

void asrc_waveform(int nt, float *u, float *d, float *asrc);

void asrc_normalized(int nt, float dt, float *u, float *d, float *asrc);

void assemble_cls(int n, float *c_ls_src, float *c_ls_bat, float *c_ls);

void assemble_J(float *J_src, float *J_bat, float *J);

void assemble_kernel(float **K_src, float **K_bat, float **K);

void average_stack_stf();

void bmpslc2(int i_ls, float *c_ls, float *a1, float *a2);

void buf2d(int n1, int n2, int i_batch, float **dat, float ***buf);

void buf3d(int n1, int n2, int n3, int i_batch, float ***dat, float ****buf);

void clean_bfile_gbi_lm();

void clean_bfile_hbi_lm();

void comp_fdk();

void comp_fdp();

void comp_for();

void comp_gbi();

void comp_gbi_lm();

void comp_hbi();

void comp_hbi_lm();

void comp_Hes();

void comp_Hnu();

void comp_ker();

void comp_rtm();

void conv2psrc_sc(int nt, int n_rec, int n_pml, int *ix_rec, int *iz_rec, float dt, float **c, float **rho, float **f, float **fp);

void conv2psrc_sn(int nx, int nz, int nt, float dt, float **c, float **rho, float **f, float **dfpdt, float **fp);

void conv2psrc_wf(int nx, int nz, int nt, float dt, float **c, float **rho, float ***f, float ***fp);

void copy_array_2d(int nx, int nz, float **m1, float **m2);

void det_con1(int iter);

void det_con2();

void diffmod_lbfgs();

void envelope(int nt, float dt, float *u, float *Eu);

void ext_2buf3(float ***buf3p);

void ext_born(int i_batch, float **ds_pert, float **dz_pert);

void ext_c_ls2(int i_batch);

void ext_save_snap(FILE *F);

void ext_seis();

void ext_snap(float ***s);

void ext_snap_for(int it_s, float **p, float ***s_p);

void ext_trace(int i_trace, int nt, float **g, float *t);

void extrap_sponge(int nx, int nz, int n_pml, float **v_in, float **v);

void fd_ddx_neg(int nx, int nz, float **w, float **d);

void fd_ddx_pos(int nx, int nz, float **w, float **d);

void fd_ddz_neg(int nx, int nz, float **w, float **d);

void fd_ddz_pos(int nx, int nz, float **w, float **d);

void free_var_fdk();

void free_var_fdp();

void free_var_for();

void free_var_gbi();

void free_var_gbi_lm();

void free_var_hbi();

void free_var_hbi_lm();

void free_var_Hes();

void free_var_Hnu();

void free_var_ker();

void free_var_rtm();

void gamQ_array_2d(int nx, int nz, float **m0, float **m);

void gen_src_2a(float **nuc, float **nug);

void gen_src_2aA();

void gen_src_2aB(float **nuc, float **nug);

void gen_src_2f(float **nuc, float **nug);

void gen_src_a();

void gen_src_io_2a(FILE *Fp_mu2, FILE *Fp_dLdcaq, FILE *Fp_dLdgaq, float **nuc, float **nug);

void gen_src_io_2aA(FILE *Fp_mu2);

void gen_src_io_2aB(FILE *Fp_dLdcaq, FILE *Fp_dLdgaq, float **nuc, float **nug);

void gen_src_io_2f(FILE *Fp_dLdcp, FILE *Fp_dLdgp, float **nuc, float **nug);

void get_rec_loc();

void get_rec_srt();

void get_search_dir(int iter);

void get_srt_range_src();

void hilbert(int nt, float dt, float *u, float *Hu);

void init_CG();

void init_ker(float **ker);

void init_wfvar();

bool inside_model(int ix, int iz);

bool inside_model_rec(int i_rec);

void interp_trace(int nt, int r_int, float *d, float *di);

void inter_io_p_dLdmaq(FILE *Fp_dLdcaq, FILE *Fp_dLdgaq, float **K_c, float **K_g);

void inter_io_q_d2Ldm2p(FILE *Fp_d2Ldc2p, FILE *Fp_d2Ldcdgp, FILE *Fp_d2Ldg2p, float **H_cc, float **H_cg, float **H_gg);

void inter_io_q_dLdmp(FILE *Fp_dLdcp, FILE *Fp_dLdgp, float **K_c, float **K_g);

void inter_nu_H2(float **nuc, float **nug, float **H2_cc, float **H2_cg, float **H2_gg, float **K_c, float **K_g);

void inter_nu_q_d2Ldm2p(float **nu_c, float **nu_g, float ***s_p, float ***s_q, float **K_c, float **K_g);

void inter_p_dLdmaq(float ***s_p, float ***s_q, float **K_c, float **K_g);

void inter_q_dLdmp(float ***s_p, float ***s_q, float **K_c, float **K_g);

void inter_q_dLdmp2(float ***s_p, float **Kh_c, float **Kh_g);

void inter_q_p(float ***s_p, float ***s_q, float **img);

void J_amplitude(int nt, float dt, float *u, float *d, float *J);

void J_envelope(int nt, float dt, float *u, float *d, float *J);

void J_traveltime(int nt, int r_int, float dt, float *u, float *d, float *J);

void J_waveform(int nt, float dt, float *u, float *d, float *J);

void J_normalized(int nt, float dt, float *u, float *d, float *J);

void linear_fitting(int n, float *x, float *y, float *m);

void load_dat();

void load_dmask();

void load_gmask();

void load_mod();

void load_nu();

void load_PC();

void load_PCil();

void load_rec();

void load_src();

void low_trim_array_2d(int nx, int nz, int n_pml, float thres, float **m);

void mask_dat();

void mask_grad();

void mask_syn();

void maxabs2d(int n1, int n2, float **d, float *m);

void mcorr(int nx, int nz, int n_pml, float **m1_c, float **m1_g, float **m2_c, float **m2_g, float *c);

void mcorr1(int nx, int nz, int n_pml, float **m1, float **m2, float *c);

void meas_res(int n_rec, int nt, int obj, float dt, float **dat, float **syn, float *J);

void precon2(int nx, int nz, float **m_c, float **m_g, float ***PC, float **Pm_c, float **Pm_g);

void print_action(int i_act);

void print_batch_info(int i_batch);

void print_elapse();

void print_iliter_index(int iter);

void print_info_fdk();

void print_info_fdp();

void print_info_for();

void print_info_gbi();

void print_info_hbi();

void print_info_Hes();

void print_info_Hnu();

void print_info_ker();

void print_info_rtm();

void print_iter_index(int iter);

void print_iter_mod(int i_mod);

void print_iter_summary();

void print_progress(int it, int nt);

void proc_CG();

void proc_d2Ldm2p(float ***buf3p, float **d2Ldc2p, float **d2Ldcdgp, float **d2Ldg2p);

void proc_dLdmaq(float ***buf3p, float **dLdcaq, float **dLdgaq);

void proc_dLdmp(float ***bufp, float **dLdcp, float **dLdgp);

void Qgam_array_2d(int nx, int nz, float **m0, float **m);

void range_trim_array_2d(int nx, int nz, int n_pml, float thres, float thresm, float **m);

void read_buf3d(int n1, int n2, int n3, int i_batch, float ****buf, float ***dat);

void read_par_fdk();

void read_par_fdp();

void read_par_for();

void read_par_gbi();

void read_par_gbi_lm();

void read_par_hbi();

void read_par_hbi_lm();

void read_par_Hes();

void read_par_Hnu();

void read_par_ker();

void read_par_rtm();

void rotate_s_lbfgs(int iter);

void save_d2Ldm2p(float ***buf3p, FILE *Fp_d2Ldc2p, FILE *Fp_d2Ldcdgp, FILE *Fp_d2Ldg2p);

void save_dLdmaq(float ***buf3p, FILE *Fp_dLdcaq, FILE *Fp_dLdgaq);

void save_dLdmp(float ***bufp, FILE *Fp_dLdcp, FILE *Fp_dLdgp);

void scale_array_2d(int nx, int nz, float c, float **m0, float **m);

void scale_par();

void setup_c_d2Ldm2();

void setup_c_dLdm();

void setup_c_dLdma();

void setup_density(int nx, int nz, float **rho, \
                   float **rho_sgx, float **rho_sgz, float **rho_sgx_inv, float **rho_sgz_inv);

void setup_fft_for();

void setup_fft_ker();

void setup_f_axis(int nt, float dt, float *f);

void setup_Gaussian_filter();

void setup_hor_filter();

void setup_k_axis(int nx, int nz, float dx, float dz, float *kx, float *kz);

void setup_k_power(int nx, int nz, float p, float *kx, float *kz, float **kp);

void setup_kjar(int nx, int nz, float f0, float f0_m, float **c0_m, float **Q, \
                float *c_max, float **c, float **gam);

void setup_kspace_for();

void setup_kspace_ker();

void setup_lp_filter();

void setup_output_for();

void setup_output_gbi();

void setup_output_hbi();

void setup_output_Hes();

void setup_output_Hnu();

void setup_output_ker();

void setup_output_rtm();

void setup_pml(bool sg, int nx, int n_pml, float dx, float dt, float pml_alpha, float c_max, float *pml);

void setup_srt();

void setup_visco(int nx, int nz, float f0, float **c, float **gam, float ***beta);

void srcest();

void srcest_gather();

void tukey2d(int nx, int nz, float alpha, float kc, float **k, float **filter);

void update_array_2d(int nx, int nz, float c, float **m0, float **d, float **m);

void update_Qarray_2d(int nx, int nz, float c, float **m0, float **d, float **m);

void update_Qdarray_2d(int nx, int nz, float c, float **m0, float **d, float **m);

void update_p();

void update_rx();

void update_rz();

void update_ux();

void update_uz();

void update_wfvar();

void wipe_sponge(int nx, int nz, int n_pml, float **v_in, float **v);

void write_dis_dat(int i_batch, int n_dat, float *dat, sf_file F_out);

void write_final2(int iter);

void write_Hes_col(int i_batch, sf_file F_c, sf_file F_g);

void write_mas_dat(int n_dat, float *dat, sf_file F_out);

void write_model(float **m, sf_file F);

void write_seis(int i_batch);

void write_snap(int i_batch);

void write_zeros(int n_zeros, sf_file F_out);
