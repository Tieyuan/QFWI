IDIR	= ../include
LDIR	= ../lib
BDIR	= ../bin
ODIR	= ../obj
FFTDIR	= ~/Software/fftw

CC	= gcc
MPICC	= mpicc

CFLAGS	= -Wall -fopenmp
IFLAGS	= -I$(IDIR) -I${RSFROOT}/include -I${FFTDIR}/include
LFLAGS	= -L$(LDIR) -L${RSFROOT}/lib -L${FFTDIR}/lib -lrsf -lfftw3f -lfftw3f_omp -lgsl -lgslcblas -lm

_INC	= fd.h \
	globvar.h

_OBJ	= add_adj_src.o \
	add_blank_sponge.o \
	add_for_src.o \
	add_inf_sponge.o \
	add_sponge.o \
	add_sn_src.o \
	add_wf_src.o \
	alloc_wfvar_deliv_fdk.o \
	alloc_wfvar_deliv_fdp.o \
	alloc_wfvar_deliv_for.o \
	alloc_wfvar_deliv_gbi.o \
	alloc_wfvar_deliv_gbi_lm.o \
	alloc_wfvar_deliv_hbi.o \
	alloc_wfvar_deliv_hbi_lm.o \
	alloc_wfvar_deliv_Hes.o \
	alloc_wfvar_deliv_Hnu.o \
	alloc_wfvar_deliv_ker.o \
	alloc_wfvar_deliv_rtm.o \
	apply_gf_smoothing.o \
	apply_kfilter.o \
	apply_srt_K.o \
	apply_srt_src_mat.o \
	apply_srt_src_vec.o \
	asrc_amplitude.o \
	asrc_envelope.o \
	asrc_rtm.o \
	asrc_traveltime.o \
	asrc_waveform.o \
	asrc_normalized.o \
	assemble_cls.o \
	assemble_J.o \
	assemble_kernel.o \
	average_stack_stf.o \
	bmpslc2.o \
	buf2d.o \
	buf3d.o \
	clean_bfile_gbi_lm.o \
	clean_bfile_hbi_lm.o \
	comp_fdk.o \
	comp_fdp.o \
	comp_for.o \
	comp_gbi.o \
	comp_gbi_lm.o \
	comp_hbi.o \
	comp_hbi_lm.o \
	comp_Hes.o \
	comp_Hnu.o \
	comp_ker.o \
	comp_rtm.o \
	conv2psrc_sc.o \
	conv2psrc_sn.o \
	conv2psrc_wf.o \
	copy_array_2d.o \
	det_con1.o \
	det_con2.o \
	diffmod_lbfgs.o \
	envelope.o \
	ext_2buf3.o \
	ext_born.o \
	ext_c_ls2.o \
	ext_save_snap.o \
	ext_seis.o \
	ext_snap.o \
	ext_snap_for.o \
	ext_trace.o \
	extrap_sponge.o \
	fd_ddx_neg.o \
	fd_ddx_pos.o \
	fd_ddz_neg.o \
	fd_ddz_pos.o \
	free_var_fdk.o \
	free_var_fdp.o \
	free_var_for.o \
	free_var_gbi.o \
	free_var_gbi_lm.o \
	free_var_hbi.o \
	free_var_hbi_lm.o \
	free_var_Hes.o \
	free_var_Hnu.o \
	free_var_ker.o \
	free_var_rtm.o \
	gamQ_array_2d.o \
	gen_src_2a.o \
	gen_src_2aA.o \
	gen_src_2aB.o \
	gen_src_2f.o \
	gen_src_a.o \
	gen_src_io_2a.o \
	gen_src_io_2aA.o \
	gen_src_io_2aB.o \
	gen_src_io_2f.o \
	get_rec_loc.o \
	get_rec_srt.o \
	get_search_dir.o \
	get_srt_range_src.o \
	hilbert.o \
	init_CG.o \
	init_ker.o \
	init_wfvar.o \
	inside_model.o \
	inside_model_rec.o \
	interp_trace.o \
	inter_io_p_dLdmaq.o \
	inter_io_q_d2Ldm2p.o \
	inter_io_q_dLdmp.o \
	inter_nu_H2.o \
	inter_nu_q_d2Ldm2p.o \
	inter_p_dLdmaq.o \
	inter_q_dLdmp.o \
	inter_q_dLdmp2.o \
	inter_q_p.o \
	J_amplitude.o \
	J_envelope.o \
	J_traveltime.o \
	J_waveform.o \
	J_normalized.o \
	linear_fitting.o \
	load_dat.o \
	load_dmask.o \
	load_gmask.o \
	load_mod.o \
	load_nu.o \
	load_PC.o \
	load_PCil.o \
	load_rec.o \
	load_src.o \
	low_trim_array_2d.o \
	mask_dat.o \
	mask_grad.o \
	mask_syn.o \
	maxabs2d.o \
	mcorr.o \
	mcorr1.o \
	meas_res.o \
	precon2.o \
	print_action.o \
	print_batch_info.o \
	print_elapse.o \
	print_iliter_index.o \
	print_info_fdk.o \
	print_info_fdp.o \
	print_info_for.o \
	print_info_gbi.o \
	print_info_hbi.o \
	print_info_Hes.o \
	print_info_Hnu.o \
	print_info_ker.o \
	print_info_rtm.o \
	print_iter_index.o \
	print_iter_mod.o \
	print_iter_summary.o \
	print_progress.o \
	proc_CG.o \
	proc_d2Ldm2p.o \
	proc_dLdmaq.o \
	proc_dLdmp.o \
	Qgam_array_2d.o \
	range_trim_array_2d.o \
	read_buf3d.o \
	read_par_fdk.o \
	read_par_fdp.o \
	read_par_for.o \
	read_par_gbi.o \
	read_par_gbi_lm.o \
	read_par_hbi.o \
	read_par_hbi_lm.o \
	read_par_Hes.o \
	read_par_Hnu.o \
	read_par_ker.o \
	read_par_rtm.o \
	rotate_s_lbfgs.o \
	save_d2Ldm2p.o \
	save_dLdmaq.o \
	save_dLdmp.o \
	scale_array_2d.o \
	scale_par.o \
	setup_c_d2Ldm2.o \
	setup_c_dLdm.o \
	setup_c_dLdma.o \
	setup_density.o \
	setup_fft_for.o \
	setup_fft_ker.o \
	setup_f_axis.o \
	setup_Gaussian_filter.o \
	setup_hor_filter.o \
	setup_k_axis.o \
	setup_k_power.o \
	setup_kjar.o \
	setup_kspace_for.o \
	setup_kspace_ker.o \
	setup_lp_filter.o \
	setup_output_for.o \
	setup_output_gbi.o \
	setup_output_hbi.o \
	setup_output_Hes.o \
	setup_output_Hnu.o \
	setup_output_ker.o \
	setup_output_rtm.o \
	setup_pml.o \
	setup_srt.o \
	setup_visco.o \
	srcest.o \
	srcest_gather.o \
	tukey2d.o \
	update_array_2d.o \
	update_Qarray_2d.o \
	update_Qdarray_2d.o \
	update_p.o \
	update_rx.o \
	update_rz.o \
	update_ux.o \
	update_uz.o \
	update_wfvar.o \
	wipe_sponge.o \
	write_dis_dat.o \
	write_final2.o \
	write_Hes_col.o \
	write_mas_dat.o \
	write_model.o \
	write_seis.o \
	write_snap.o \
	write_zeros.o

INC	= $(patsubst %,$(IDIR)/%,$(_INCS))
OBJ	= $(patsubst %,$(ODIR)/%,$(_OBJ))

all: fivemen_for fivemen_ker fivemen_Hnu fivemen_gbi fivemen_hbi fivemen_gbi_lm fivemen_hbi_lm fivemen_rtm \
	 dev_fdk dev_fdp dev_Hes

$(ODIR)/%.o: %.c $(INC)
	$(MPICC) -c -o $@ $< $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_for: $(OBJ) $(ODIR)/fivemen_for.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_ker: $(OBJ) $(ODIR)/fivemen_ker.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_Hnu: $(OBJ) $(ODIR)/fivemen_Hnu.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_gbi: $(OBJ) $(ODIR)/fivemen_gbi.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_gbi_lm: $(OBJ) $(ODIR)/fivemen_gbi_lm.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_hbi: $(OBJ) $(ODIR)/fivemen_hbi.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_hbi_lm: $(OBJ) $(ODIR)/fivemen_hbi_lm.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

fivemen_rtm: $(OBJ) $(ODIR)/fivemen_rtm.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

dev_fdk:  $(OBJ) $(ODIR)/dev_fdk.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

dev_fdp:  $(OBJ) $(ODIR)/dev_fdp.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

dev_Hes:  $(OBJ) $(ODIR)/dev_Hes.o
	$(MPICC) -o $(BDIR)/$@ $^ $(CFLAGS) $(IFLAGS) $(LFLAGS)

.PHONY: clean

clean:
	rm -f $(ODIR)/*.o $(BDIR)/* *~ core $(IDIR)/*~ 
