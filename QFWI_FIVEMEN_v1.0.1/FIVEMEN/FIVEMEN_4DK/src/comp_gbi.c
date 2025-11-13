/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_gbi.c: Conduct gradient-based waveform inversion
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <math.h>
#include <mpi.h>
#include <fd.h>
#include <rsf.h>
#include <stdio.h>

void comp_gbi()
/*< Conduct gradient-based waveform inversion >*/
{
    extern bool verb, prog, upc, upg, srt, Qcom, usegmask, oip, lp, converged, earstop, useestf;
    extern int iter_max, i_ls, n_batch, n_src, n_proc, pid, i_src, it, nt, nt_stf, n_rec, nx, nz, n_pml, n_estiter, i_giter;
    extern float swp, swa, f0, J_src, J, dc_max, dg_max, lspertc, lspertg, c_d, g_d, alpha_c, alpha_g;
    extern float *c_ls_src, *c_ls_bat, *c_ls;
    extern float **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g, **syn, **src_a, **c, **gam, **rho,\
                 **ds_pertc, **ds_pertg, **dz_pertc, **dz_pertg, **c_bak, **gam_bak, **opt_p_c, **opt_p_g;
    extern float **h_c_src, **h_g_src, **h_c_bat, **h_g_bat, **h_c, **h_g;
    extern float ***s_p, ***s_q, ***bufs, ***bufz, ***beta;
    extern sf_file F_Hc, F_Hg, F_syn, F_J, F_Hdc, F_Hdg, F_estf;
    extern int *ietrc_src, *ietrc;
    extern float **estf_src, **estf, **stf, **ostf;
    extern const float c_min, gam_min;
    extern float c0m_u, c0m_l, Q_u, Q_l, f0_m, c_a, g_a;

    int iter, i_batch;
    float J_bat;
    float c_u, c_l, g_u, g_l;

    if (pid == 0 && verb)   print_info_gbi();               // Print module information

    for (iter = 0; iter < iter_max; iter++) {

        if (pid == 0 && verb) print_iter_index(iter);       // Print iteration index
        setup_c_dLdm();                                     // Set up the interaction coefficients
	i_giter = iter;

        /*-------------------------------------------------------------------------------------------------------------
        *  Gradient Computation:
        *       > Forward simulation
        *       > Adjoint simulation
        *       > Wavefield interaction
        -------------------------------------------------------------------------------------------------------------*/

        if (pid == 0 && verb)   print_iter_mod(0);          // Print iteration module
        J = 0;                                              // Initialize objective function (assembled)
        init_ker(g_c);                                      // Initialize velocity kernel (assembled)
        init_ker(g_g);                                      // Initialize attenuation kernel (assembled)
        init_ker(h_c);                                      // Initialize velocity kernel (assembled)
        init_ker(h_g);                                      // Initialize attenuation kernel (assembled)
	if (iter == 0) copy_array_2d(n_src, nt_stf, stf, ostf);
	if (iter % n_estiter == 0) {
	   copy_array_2d(n_src, nt_stf, ostf, stf);
           memset(estf_src[0], 0, nt * n_src * sizeof(float));
           memset(estf[0], 0, nt * n_src * sizeof(float));
           memset(ietrc_src, 0, n_src * sizeof(int));
           memset(ietrc, 0, n_src * sizeof(int));
           converged = false;                                  // Initialize convergence status

	   if (useestf) {
              for (i_batch = 0; i_batch < n_batch; i_batch++)
              {
                  if (pid == 0 && verb)                   print_batch_info(i_batch);
                  i_src = n_proc * i_batch + pid;                         // Source index

                  if (i_src < n_src) {                                    // Handle the leftover processes of the last batch
                     get_rec_loc();                                      // Get the receiver locations for the current source

                     /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
                     if (pid == 0 && verb && prog)       print_action(0);
                     swp = 1.; swa = 1.; lp = false;                     // Default simulation parameters
                     init_wfvar();                                       // Initialize wavefield state variables
                     memset(syn[0], 0, n_rec * nt * sizeof(float));
                     for (it = 0; it < nt; it++) {                       // Time loop
                         if (pid == 0 && verb && prog)   print_progress(it, nt);
                         update_wfvar();                                 // Update wavefield state variables
                         add_for_src();                                  // Add additive point source
                         ext_seis();                                     // Extract synthetic seismograms at the receivers
                         ext_snap(s_p);                                  // Extract wavefield snapshots
                     }
                     mask_syn();                                         // Apply mask on the synthetic
		     srcest();
                  }
              }

              MPI_Barrier(MPI_COMM_WORLD);
	      MPI_Allreduce(ietrc_src, ietrc, n_src, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	      MPI_Allreduce(estf_src[0], estf[0], nt * n_src, MPI_FLOAT, MPI_SUM, MPI_COMM_WORLD);
              srcest_gather();
	   }
	}

	average_stack_stf();

        for (i_batch = 0; i_batch < n_batch; i_batch++)
        {
            if (pid == 0 && verb)                   print_batch_info(i_batch);
            i_src = n_proc * i_batch + pid;                         // Source index
            J_src = 0.;                                             // Initialize objective function (each source)
            init_ker(g_c_src);                                      // Initialize velocity kernel (each source)
            init_ker(g_g_src);                                      // Initialize attenuation kernel (each source)
            init_ker(h_c_src);                                      // Initialize velocity kernel (each source)
            init_ker(h_g_src);                                      // Initialize attenuation kernel (each source)

            if (i_src < n_src) {                                    // Handle the leftover processes of the last batch
                get_rec_loc();                                      // Get the receiver locations for the current source
                get_rec_srt();                                      // Get the receiver SRT coefficients for the current source
                if (srt)    get_srt_range_src();                    // Get the source SRT range

                /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
                if (pid == 0 && verb && prog)       print_action(0);
                swp = 1.; swa = 1.; lp = false;                     // Default simulation parameters
                init_wfvar();                                       // Initialize wavefield state variables
                memset(syn[0], 0, n_rec * nt * sizeof(float));
                for (it = 0; it < nt; it++) {                       // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                 // Update wavefield state variables
                    add_for_src();                                  // Add additive point source
                    ext_seis();                                     // Extract synthetic seismograms at the receivers
                    ext_snap(s_p);                                  // Extract wavefield snapshots
                }
                mask_syn();                                         // Apply mask on the synthetic
                gen_src_a();                                        // Generate the adjoint source
                buf2d(nt, n_rec, i_batch, syn, bufs);             // Save the synthetics to a buffer
                buf2d(nt, n_rec, i_batch, src_a, bufz);             // Save the adjoint sources to a buffer

                /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
                if (Qcom) {
                    if (pid == 0 && verb && prog)       print_action(12);
                    swp = 1.; swa = -1.; lp = true;                 // Q-compensation manipulation
                    init_wfvar();                                   // Initialize wavefield state variables
                    for (it = 0; it < nt; it++) {                   // Time loop
                        if (pid == 0 && verb && prog)   print_progress(it, nt);
                        update_wfvar();                             // Update wavefield state variables
                        add_for_src();                              // Add additive point source
                        ext_snap(s_p);                              // Extract wavefield snapshots
                    }
                    swp = 1.; swa = 1.; lp = false;                 // Turn-off Q-compensation manipulation
                }

                /*-------------------------------- ADJOINT SIMULATION ------------------------------------*/
                if (pid == 0 && verb && prog)       print_action(1);
                if (Qcom)   {swp = 1.; swa = -1.; lp = true;}       // Q-compensation manipulation
                init_wfvar();                                       // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                       // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                 // Update wavefield state variables
                    add_adj_src();                                  // Add adjoint sources
                    ext_snap(s_q);                                  // Extract wavefield snapshots
                }
                swp = 1.; swa = 1.; lp = false;                     // Turn-off Q-compensation manipulation

                /*------------------------------- WAVEFIELD INTERACTION ----------------------------------*/
                if (pid == 0 && verb && prog)       print_action(2);
                for (it = 1; it < nt - 1; it++) {                   // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                    inter_q_dLdmp(s_p, s_q, g_c_src, g_g_src);      // Wavefield interaction
                    inter_q_dLdmp2(s_p, h_c_src, h_g_src);      // Wavefield interaction
                }
                if (srt) {                                          // Apply SRT to the gradient
                    apply_srt_K(g_c_src);
                    apply_srt_K(g_g_src);
                }
            }
            // Misc processing
            MPI_Barrier(MPI_COMM_WORLD);
            assemble_J(&J_src, &J_bat, &J);                                 // Assemble objective function
            assemble_kernel(g_c_src, g_c_bat, g_c);                         // Assemble velocity (c) kernel
            assemble_kernel(g_g_src, g_g_bat, g_g);                         // Assemble attenuation (gamma) kernel
            assemble_kernel(h_c_src, h_c_bat, h_c);                         // Assemble velocity (c) kernel
            assemble_kernel(h_g_src, h_g_bat, h_g);                         // Assemble attenuation (gamma) kernel
            if (oip)    write_dis_dat(i_batch, nt * n_rec, syn[0], F_syn);  // Output synthetic seismograms
        }

        // Broadcast kernel
        MPI_Bcast(g_c[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);
        MPI_Bcast(g_g[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);
        MPI_Bcast(h_c[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);
        MPI_Bcast(h_g[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);

        // Compute search direction based on different optimization algorithms
        get_search_dir(iter);
        
        // Wipe the values in the PML sponges
        wipe_sponge(nx, nz, n_pml, opt_p_c, opt_p_c);
        wipe_sponge(nx, nz, n_pml, opt_p_g, opt_p_g);

        // Output intermediate products
        if (oip) {
            write_mas_dat(nx * nz, c[0],   F_Hc);           // Output velocity (c) model
            write_mas_dat(nx * nz, gam[0], F_Hg);           // Output attenuation (gamma) model
            write_mas_dat(1,       &J,     F_J);            // Output objective function
            write_mas_dat(nx * nz, opt_p_c[0], F_Hdc);      // Output velocity (c) update direction 
            write_mas_dat(nx * nz, opt_p_g[0], F_Hdg);      // Output attenuation (gamma) update direction
	    write_mas_dat(nt_stf * n_src, stf[0], F_estf);
        }

        // Determine if the FWI is converged based on the objection function slope criteria
        if (earstop)    det_con1(iter);         // Determine convergence
        if (converged) {
            alpha_c = 0;                        // Dummy step length
            alpha_g = 0;                        // Dummy step length
            write_mas_dat(1, &alpha_c, F_J);    // Broadcast (and Output) velocity (c) step length
            write_mas_dat(1, &alpha_g, F_J);    // Broadcast (and Output) attenuation (gamma) step length
            break;                              // Break the inversion loop if converged
        }
        
        /*-------------------------------------------------------------------------------------------------------------
        *  Line search:
        *       > Born modeling of velocity perturbation (finite difference)
        *       > Born modeling of attenuation perturbation (finite difference)
        *       > BMPSLC (Born-based multiparameter step length computation)
        *       > Determine convergence and update model
        -------------------------------------------------------------------------------------------------------------*/

        if (pid == 0 && verb)   print_iter_mod(1);  // Print iteration module
        maxabs2d(nx, nz, opt_p_c, &dc_max);         // Find the maximum abs. value of the update direction (c)
        maxabs2d(nx, nz, opt_p_g, &dg_max);         // Find the maximum abs. value of the update direction (gamma)
	if (i_ls == 4) {
	   if (dc_max > dg_max) dg_max = dc_max;
	   if (dc_max < dg_max) dc_max = dg_max;
	}
        memset(c_ls, 0, 6 * sizeof(float));         // Initialize line search linear system (assembled)
        copy_array_2d(nx, nz, c,   c_bak);          // Back up the current velocity (c) model
        copy_array_2d(nx, nz, gam, gam_bak);        // Back up the current attenuation (gamma) model
        
        for (i_batch = 0; i_batch < n_batch; i_batch++) {
            if (pid == 0 && verb)                   print_batch_info(i_batch);
            i_src = n_proc * i_batch + pid;             // Source index
            memset(c_ls_src, 0, 6 * sizeof(float));     // Initialize line search linear system coef. (each source)

            if (i_src < n_src) {                        // Handle the leftover processes of the last batch
                get_rec_loc();                          // Get the receiver locations for the current source

                if (upc) {
                    /*------------------------------ BORN MODELING (C PERT.) ---------------------------------*/
                    update_array_2d(nx, nz, lspertc * c_d / dc_max, c, opt_p_c, c);     // Velocity (c) perturbation
                    if (i_ls == 4) update_array_2d(nx, nz, lspertg * g_d / dg_max, gam, opt_p_g, gam); // Attenuation (gamma) perturbation
                    low_trim_array_2d(nx, nz, n_pml, c_min, c);                                // Trim the velocity model
                    low_trim_array_2d(nx, nz, n_pml, gam_min, gam);                     // Trim the attenuation model
                    extrap_sponge(nx, nz, n_pml, c,   c);                               // Extrapolate the PML sponges
                    extrap_sponge(nx, nz, n_pml, gam, gam);                             // Extrapolate the PML sponges
                    setup_visco(nx, nz, f0, c, gam, beta);                              // Set up wave equation coefficients
                    if (pid == 0 && verb && prog)       print_action(10);
                    init_wfvar();                                                       // Initialize wavefield state variables
                    memset(syn[0], 0, n_rec * nt * sizeof(float));
                    for (it = 0; it < nt; it++) {                                       // Time loop
                        if (pid == 0 && verb && prog)   print_progress(it, nt);
                        update_wfvar();                                                 // Update wavefield state variables
                        add_for_src();                                                  // Add additive point source
                        ext_seis();                                                     // Extract synthetic seismograms at the receivers
                    }
                    mask_syn();                                                         // Apply mask on the synthetic
                    gen_src_a();                                                        // Generate the adjoint source
                    ext_born(i_batch, ds_pertc, dz_pertc);                              // Extract Born modeling synthetics
                    copy_array_2d(nx, nz, c_bak, c);                                    // Undo velocity (c) perturbation
                    copy_array_2d(nx, nz, gam_bak, gam);                                // Undo attenuation (gamma) perturbation
                }

                if (upg) {
                    /*------------------------------ BORN MODELING (G PERT.) ---------------------------------*/
                    if (i_ls == 4) update_array_2d(nx, nz, lspertc * c_d / dc_max, c, opt_p_c, c);     // Velocity (c) perturbation
                    update_array_2d(nx, nz, lspertg * g_d / dg_max, gam, opt_p_g, gam); // Attenuation (gamma) perturbation
                    low_trim_array_2d(nx, nz, n_pml, c_min, c);                                // Trim the velocity model
                    low_trim_array_2d(nx, nz, n_pml, gam_min, gam);                     // Trim the attenuation model
                    extrap_sponge(nx, nz, n_pml, c,   c);                               // Extrapolate the PML sponges
                    extrap_sponge(nx, nz, n_pml, gam, gam);                             // Extrapolate the PML sponges
                    setup_visco(nx, nz, f0, c, gam, beta);                              // Set up wave equation coefficients
                    if (pid == 0 && verb && prog)       print_action(11);
                    init_wfvar();                                                       // Initialize wavefield state variables
                    memset(syn[0], 0, n_rec * nt * sizeof(float));
                    for (it = 0; it < nt; it++) {                                       // Time loop
                        if (pid == 0 && verb && prog)   print_progress(it, nt);
                        update_wfvar();                                                 // Update wavefield state variables
                        add_for_src();                                                  // Add additive point source
                        ext_seis();                                                     // Extract synthetic seismograms at the receivers
                    }
                    mask_syn();                                                         // Apply mask on the synthetic
                    gen_src_a();                                                        // Generate the adjoint source
                    ext_born(i_batch, ds_pertg, dz_pertg);                              // Extract Born modeling synthetics
                    copy_array_2d(nx, nz, c_bak, c);                                    // Undo velocity (c) perturbation
                    copy_array_2d(nx, nz, gam_bak, gam);                                // Undo attenuation (gamma) perturbation
                }
                ext_c_ls2(i_batch);                                                 // Extract parameters for the line search linear system
            }
            MPI_Barrier(MPI_COMM_WORLD);
            assemble_cls(6, c_ls_src, c_ls_bat, c_ls);                              // Assemble line search linear system coef.
        }

        /*--------------------------------------- BMPSLC -----------------------------------------*/
        bmpslc2(i_ls, c_ls, &alpha_c, &alpha_g);                // Step length computation
        MPI_Bcast(&alpha_c, 1, MPI_FLOAT, 0, MPI_COMM_WORLD);   // Broadcast velocity step length
        MPI_Bcast(&alpha_g, 1, MPI_FLOAT, 0, MPI_COMM_WORLD);   // Broadcast attenuation step length
        if (oip) {
            write_mas_dat(1, &alpha_c, F_J);                    // Broadcast (and Output) velocity (c) step length
            write_mas_dat(1, &alpha_g, F_J);                    // Broadcast (and Output) attenuation (gamma) step length
        }
        if (pid == 0 && verb)   print_iter_summary();           // Print iteration summary
        
        /*------------------------------------ MODEL UPDATE --------------------------------------*/
        det_con2();                                                                     // Determine convergence
        if (converged)  break;                                                          // Break the inversion loop if converged
        update_array_2d(nx, nz, lspertc * alpha_c * c_d / dc_max, c,   opt_p_c, c);     // Update velocity (c) model
        update_array_2d(nx, nz, lspertg * alpha_g * g_d / dg_max, gam, opt_p_g, gam);   // Update attenuation (gamma) model
        low_trim_array_2d(nx, nz, n_pml, c_min, c);                                            // Trim the velocity (c) model
        low_trim_array_2d(nx, nz, n_pml, gam_min, gam);                                        // Trim the attenuation (gamma) model
        g_u = atan(1 / Q_l) / SF_PI;
        g_l = atan(1 / Q_u) / SF_PI;
        c_u = c0m_u * pow((f0 / f0_m), g_a) * cos(SF_PI * g_a / 2);
        c_l = c0m_l * pow((f0 / f0_m), g_a) * cos(SF_PI * g_a / 2);
        //range_trim_array_2d(nx, nz, n_pml, c_l, c_u, c);                                            // Trim the velocity (c) model
        //range_trim_array_2d(nx, nz, n_pml, g_l, g_u, gam);                                        // Trim the attenuation (gamma) model
        extrap_sponge(nx, nz, n_pml, c,   c);                                                 // Extrapolate the PML sponges
        extrap_sponge(nx, nz, n_pml, gam, gam);                                               // Extrapolate the PML sponges
        // GXNL
        // rotate_s_lbfgs(iter);                                                              // Process update for L-BFGS
        diffmod_lbfgs();                                                                      // Compute the model difference for the L-BFGS optimization
        // GXNL
        setup_visco(nx, nz, f0, c, gam, beta);                                                // Set up wave equation coefficients
    }
    MPI_Barrier(MPI_COMM_WORLD);
    write_final2(iter);                                                             // Output final velocity and attenuation models
}
