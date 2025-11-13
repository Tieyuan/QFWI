/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_hbi_lm.c: Conduct Hessian-based waveform inversion with limited memory
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 10/12/2021
--------------------------------------------------------------------------------*/

#include <math.h>
#include <mpi.h>
#include <fd.h>

void comp_hbi_lm()
/*< Conduct Hessian-based waveform inversion with limited memory >*/
{
    extern bool verb, prog, srt, usegmask, oip, ilconverged, converged, gnh, usesmo, usehorf;
    extern int iter_max, il_max, iter_il, i_ls, n_batch, n_src, n_proc, pid, i_src, it, nt, n_rec, nx, nz, n_pml, nrx_gf, nrz_gf;
    extern float f0, J_src, J, dc_max, dg_max, lspertc, lspertg, c_d, g_d, alpha_c, alpha_g;
    extern float *c_ls_src, *c_ls_bat, *c_ls;
    extern float **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g, **syn, **src_a, **c, **gam, **rho,\
                 **H2_cc_src, **H2_cg_src, **H2_gg_src, **H2_cc_bat, **H2_cg_bat, **H2_gg_bat, **H2_cc, **H2_cg, **H2_gg, \
                 **xi_c_src, **xi_g_src, **xi_c_bat, **xi_g_bat, **xi_c, **xi_g, **cg_p_c, **cg_p_g, \
                 **delta_c, **delta_g, **src_2_p, \
                 **ds_pertc, **ds_pertg, **dz_pertc, **dz_pertg, **c_bak, **gam_bak, \
                 **gf, **horfilter;
    extern float ***bufs, ***bufz, ***buf3p, ***beta;
    extern char *bdir;
    extern sf_file F_Hc, F_Hg, F_syn, F_J, F_HKc, F_HKg, F_deltac, F_deltag, F_Hdc, F_Hdg;
    extern const float c_min, gam_min;

    int iter, i_batch;
    float J_bat;
    char F_dLdcp[100], F_dLdgp[100], F_dLdcaq[100], F_dLdgaq[100], F_d2Ldc2p[100], F_d2Ldcdgp[100], F_d2Ldg2p[100], F_mu2[100];
    FILE *Fp_dLdcp, *Fp_dLdgp, *Fp_dLdcaq, *Fp_dLdgaq, *Fp_d2Ldc2p, *Fp_d2Ldcdgp, *Fp_d2Ldg2p, *Fp_mu2;

    if (pid == 0 && verb)   print_info_hbi();               // Print module information

    for (iter = 0; iter < iter_max; iter++)
    {
        if (pid == 0 && verb) print_iter_index(iter);       // Print iteration index
        setup_c_dLdm();     // Set up the interaction coefficients
        setup_c_dLdma();    // Set up the interaction coefficients (for 2nd-order adjoint-state method)
        setup_c_d2Ldm2();   // Set up the interaction coefficients (for 2nd-order adjoint-state method)

        /*-------------------------------------------------------------------------------------------------------------
        *  Gradient Computation:
        *       > Forward simulation
        *       > Adjoint simulation and wavefield interaction
        -------------------------------------------------------------------------------------------------------------*/

        if (pid == 0 && verb)   print_iter_mod(0);          // Print iteration module
        J = 0;                                              // Initialize objective function (assembled)
        init_ker(g_c);                                      // Initialize velocity kernel (assembled)
        init_ker(g_g);                                      // Initialize attenuation kernel (assembled)
        init_ker(H2_cc);                                    // Initialize <q, d^2L/dc^2> (assembled)
        init_ker(H2_cg);                                    // Initialize <q, d^2L/dcdg> (assembled)
        init_ker(H2_gg);                                    // Initialize <q, d^2L/dg^2> (assembled)
        converged = false;                                  // Initialize convergence status

        for (i_batch = 0; i_batch < n_batch; i_batch++)
        {
            if (pid == 0 && verb)                   print_batch_info(i_batch);
            i_src = n_proc * i_batch + pid;                         // Source index
            J_src = 0.;                                             // Initialize objective function (each source)
            init_ker(g_c_src);                                      // Initialize velocity kernel (each source)
            init_ker(g_g_src);                                      // Initialize attenuation kernel (each source)
            init_ker(H2_cc_src);                                    // Initialize <q, d^2L/dc^2> (each source)
            init_ker(H2_cg_src);                                    // Initialize <q, d^2L/dcdg> (each source)
            init_ker(H2_gg_src);                                    // Initialize <q, d^2L/dg^2> (each source)

            if (i_src < n_src) {                                    // Handle the leftover processes of the last batch
                get_rec_loc();                                      // Get the receiver locations for the current source
                get_rec_srt();                                      // Get the receiver SRT coefficients for the current source
                if (srt)    get_srt_range_src();                    // Get the source SRT range
                
                // Open the binary files for dL/dm p, d^2L/dm^2 p and (dL/dm)* q
                sprintf(F_dLdcp,    "%s/dLdcp_%.4d.bin",    bdir, i_src);    // binary file to store dL/dc p
                sprintf(F_dLdgp,    "%s/dLdgp_%.4d.bin",    bdir, i_src);    // binary file to store dL/dg p
                sprintf(F_dLdcaq,   "%s/dLdcaq_%.4d.bin",   bdir, i_src);    // binary file to store (dL/dc)* q
                sprintf(F_dLdgaq,   "%s/dLdgaq_%.4d.bin",   bdir, i_src);    // binary file to store (dL/dg)* q
                sprintf(F_d2Ldc2p,  "%s/d2Ldc2p_%.4d.bin",  bdir, i_src);    // binary file to store d^2L/dc^2 p
                sprintf(F_d2Ldcdgp, "%s/d2Ldcdgp_%.4d.bin", bdir, i_src);    // binary file to store d^2L/dcdg p
                sprintf(F_d2Ldg2p,  "%s/d2Ldg2p_%.4d.bin",  bdir, i_src);    // binary file to store d^2L/dg^2 p
                Fp_dLdcp    = fopen(F_dLdcp,    "wb+");                     // Open the binary file for dL/dc p
                Fp_dLdgp    = fopen(F_dLdgp,    "wb+");                     // Open the binary file for dL/dg p
                Fp_dLdcaq   = fopen(F_dLdcaq,   "wb+");                     // Open the binary file for (dL/dc)* q
                Fp_dLdgaq   = fopen(F_dLdgaq,   "wb+");                     // Open the binary file for (dL/dg)* q
                Fp_d2Ldc2p  = fopen(F_d2Ldc2p,  "wb+");                     // Open the binary file for d^2L/dc^2 p
                Fp_d2Ldcdgp = fopen(F_d2Ldcdgp, "wb+");                     // Open the binary file for d^2L/dcdg p
                Fp_d2Ldg2p  = fopen(F_d2Ldg2p,  "wb+");                     // Open the binary file for d^2L/dg^2 p

                /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
                if (pid == 0 && verb && prog)       print_action(0);
                init_wfvar();                                       // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                       // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                 // Update wavefield state variables
                    add_for_src();                                  // Add additive point source
                    ext_seis();                                     // Extract synthetic seismograms at the receivers
                    ext_2buf3(buf3p);                               // Extract wavefeield snapshots to a 3-slice buffer
                    save_dLdmp(buf3p, Fp_dLdcp, Fp_dLdgp);          // Compute dL/dm p from the buffer and save to disk
                    if (!gnh)    save_d2Ldm2p(buf3p, \
                        Fp_d2Ldc2p, Fp_d2Ldcdgp, Fp_d2Ldg2p);       // Compute d^2L/dm^2 p from the buffer and save to disk
                }
                mask_syn();                                         // Apply mask on the synthetic
                gen_src_a();                                        // Generate the adjoint source
                buf2d(nt, n_rec, i_batch, syn,   bufs);             // Save the synthetics to a buffer
                buf2d(nt, n_rec, i_batch, src_a, bufz);             // Save the adjoint sources to a buffer

                /*-------------------------------- ADJOINT SIMULATION ------------------------------------*/
                if (pid == 0 && verb && prog)       print_action(1);
                init_wfvar();                                                   // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                                   // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                             // Update wavefield state variables
                    add_adj_src();                                              // Add adjoint sources
                    ext_2buf3(buf3p);                                           // Extract wavefeield snapshots to a 3-slice buffer
                    save_dLdmaq(buf3p, Fp_dLdcaq, Fp_dLdgaq);                   // Compute (dL/dm)* q from the buffer and save to disk
                    inter_io_q_dLdmp(Fp_dLdcp, Fp_dLdgp, \
                                    g_c_src, g_g_src);                          // Wavefield interaction -<q, (dL/dm)p>
                    if (!gnh)   inter_io_q_d2Ldm2p(Fp_d2Ldc2p, Fp_d2Ldcdgp, \
                                Fp_d2Ldg2p, H2_cc_src, H2_cg_src, H2_gg_src);   // Wavefield interaction <q, d^2L/dm^2 p>
                }
                
                if (srt) {                                                      // Apply SRT to the gradient and H2
                    apply_srt_K(g_c_src);
                    apply_srt_K(g_g_src);
                }
                if (usegmask) {                                                 // Apply gradient mask
                    mask_grad(g_c_src);
                    mask_grad(g_g_src);
                    if (!gnh) {
                        mask_grad(H2_cc_src);
                        mask_grad(H2_cg_src);
                        mask_grad(H2_gg_src);
                    }
                }
                // Close the binary files for dL/dm p, d^2L/dm^2 p and (dL/dm)* q
                fclose(Fp_dLdcp);                                           // Close the binary files for dL/dc p
                fclose(Fp_dLdgp);                                           // Close the binary files for dL/dg p
                fclose(Fp_dLdcaq);                                          // Close the binary files for (dL/dc)* q
                fclose(Fp_dLdgaq);                                          // Close the binary files for (dL/dg)* q
                fclose(Fp_d2Ldc2p);                                         // Close the binary files for d^2L/dc^2 p
                fclose(Fp_d2Ldcdgp);                                        // Close the binary files for d^2L/dcdg p
                fclose(Fp_d2Ldg2p);                                         // Close the binary files for d^2L/dg^2 p
            }

            // Misc processing
            MPI_Barrier(MPI_COMM_WORLD);
            assemble_J(&J_src, &J_bat, &J);                                 // Assemble objective function
            assemble_kernel(g_c_src, g_c_bat, g_c);                         // Assemble velocity (c) kernel
            assemble_kernel(g_g_src, g_g_bat, g_g);                         // Assemble attenuation (gamma) kernel
            if (!gnh)   assemble_kernel(H2_cc_src, H2_cc_bat, H2_cc);       // Assemble <q, d^2L/dc^2 p>
            if (!gnh)   assemble_kernel(H2_cg_src, H2_cg_bat, H2_cg);       // Assemble <q, d^2L/dcdg p>
            if (!gnh)   assemble_kernel(H2_gg_src, H2_gg_bat, H2_gg);       // Assemble <q, d^2L/dg^2 p>
            if (oip)    write_dis_dat(i_batch, nt * n_rec, syn[0], F_syn);  // Output synthetic seismograms
        }

        // Broadcast kernel
        MPI_Bcast(g_c[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);
        MPI_Bcast(g_g[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);

        // Wipe the values in the PML sponges
        wipe_sponge(nx, nz, n_pml, g_c, g_c);
        wipe_sponge(nx, nz, n_pml, g_g, g_g);

        // Output intermediate products
        if (oip) {
            write_mas_dat(nx * nz, c[0],   F_Hc);       // Output velocity (c) model
            write_mas_dat(nx * nz, gam[0], F_Hg);       // Output attenuation (gamma) model
            write_mas_dat(1,       &J,     F_J);        // Output objective function
            write_mas_dat(nx * nz, g_c[0], F_HKc);      // Output velocity (c) gradient
            write_mas_dat(nx * nz, g_g[0], F_HKg);      // Output attenuation (gamma) gradient
        }

        /*-------------------------------------------------------------------------------------------------------------
        *  CG Inner Loop:
        *       > Hessian-vector product computation xi = H p (mostly distributed)
        *           > 2nd-order forward simulation and compute Term 2 of Hnu
        *           > 2nd-order adjoint simulation and compute Term 1 of Hnu
        *           > Assemble Hnu (Term 1 + Term 2) and add Term 3
        *       > Post-processing to update delta_m
        -------------------------------------------------------------------------------------------------------------*/

        if (pid == 0 && verb)   print_iter_mod(2);                  // Print iteration module
        init_CG();                                                  // Initialize CG inner loop

        for (iter_il = 0; iter_il < il_max; iter_il++)              // Inner loop
        {
            if (pid == 0 && verb)   print_iliter_index(iter_il);    // Print inner loop iteration index

            // Hessian-vector product computation
            init_ker(xi_c);                                         // Initialize velocity part of Hessian-vector product (each source)
            init_ker(xi_g);                                         // Initialize attenuation part of Hessian-vector product (each source)

            for (i_batch = 0; i_batch < n_batch; i_batch++)
            {
                if (pid == 0 && verb)                   print_batch_info(i_batch);
                i_src = n_proc * i_batch + pid;                     // Source index
                init_ker(xi_c_src);                                 // Initialize velocity part of Hessian-vector product (each source)
                init_ker(xi_g_src);                                 // Initialize attenuation part of Hessian-vector product (each source)

                if (i_src < n_src) {                                // Handle the leftover processes of the last batch
                    get_rec_loc();                                  // Get the receiver locations for the current source
                    get_rec_srt();                                  // Get the receiver SRT coefficients for the current source
                    if (srt)    get_srt_range_src();                // Get the source SRT range

                    // Open the binary files for dL/dm p, (dL/dm)* q and mu2
                    sprintf(F_dLdcp,  "%s/dLdcp_%.4d.bin",  bdir, i_src);    // binary file to store dL/dc p
                    sprintf(F_dLdgp,  "%s/dLdgp_%.4d.bin",  bdir, i_src);    // binary file to store dL/dg p
                    sprintf(F_dLdcaq, "%s/dLdcaq_%.4d.bin", bdir, i_src);    // binary file to store (dL/dc)* q
                    sprintf(F_dLdgaq, "%s/dLdgaq_%.4d.bin", bdir, i_src);    // binary file to store (dL/dg)* q
                    sprintf(F_mu2,    "%s/mu2_%.4d.bin",    bdir, i_src);    // binary file to store mu2
                    Fp_dLdcp  = fopen(F_dLdcp,  "rb");                      // Open the binary file for dL/dc p
                    Fp_dLdgp  = fopen(F_dLdgp,  "rb");                      // Open the binary file for dL/dg p
                    Fp_dLdcaq = fopen(F_dLdcaq, "rb");                      // Open the binary file for (dL/dc)* q
                    Fp_dLdgaq = fopen(F_dLdgaq, "rb");                      // Open the binary file for (dL/dg)* q
                    Fp_mu2    = fopen(F_mu2,    "wb+");                     // Open the binary file for mu2

                    /*---------------------------- 2ND-ORDER FORWARD SIMULATION ------------------------------*/
                    if (pid == 0 && verb && prog)       print_action(4);
                    init_wfvar();
                    for (it = 0; it < nt; it++) {                           // Time loop
                        if (pid == 0 && verb && prog)   print_progress(it, nt);
                        gen_src_io_2f(Fp_dLdcp, Fp_dLdgp, \
                                    cg_p_c, cg_p_g);                        // Generate the 2nd-order forward source
                        update_wfvar();                                     // Update wavefield state variables
                        add_sn_src(src_2_p);                                // Add snapshot-type source
                        ext_save_snap(Fp_mu2);                              // Extract wavefield snapshots
                        if (!gnh)   inter_io_p_dLdmaq(Fp_dLdcaq, Fp_dLdgaq, \
                                        xi_c_src, xi_g_src);                // Wavefield interaction -<mu2, (dL/dm)*q> (Term 2)
                    }

                    /*---------------------------- 2ND-ORDER ADJOINT SIMULATION ------------------------------*/
                    if (pid == 0 && verb && prog)       print_action(6);
                    init_wfvar();
                    for (it = 0; it < nt; it++) {                   // Time loop
                        if (pid == 0 && verb && prog)   print_progress(it, nt);
                        gen_src_io_2a(Fp_mu2, Fp_dLdcaq, Fp_dLdgaq, \
                                    cg_p_c, cg_p_g);                // Generate the 2nd-order adjoint source
                        update_wfvar();                             // Update wavefield state variables
                        add_sn_src(src_2_p);                        // Add snapshot-type source
                        inter_io_q_dLdmp(Fp_dLdcp, Fp_dLdgp, \
                                    xi_c_src, xi_g_src);            // Wavefield interaction -<mu1, (dL/dm)p> (Term 1)
                    }

                    if (srt) {                                      // Apply SRT to the Hessian-vector product
                        apply_srt_K(xi_c_src);
                        apply_srt_K(xi_g_src);
                    }
                    if (usegmask) {                                 // Apply gradient mask
                        mask_grad(xi_c_src);
                        mask_grad(xi_g_src);
                    }

                    // Close the binary files for dL/dm p, (dL/dm)* q and mu2
                    fclose(Fp_dLdcp);                                           // Close the binary files for dL/dc p
                    fclose(Fp_dLdgp);                                           // Close the binary files for dL/dg p
                    fclose(Fp_dLdcaq);                                          // Close the binary files for (dL/dc)* q
                    fclose(Fp_dLdgaq);                                          // Close the binary files for (dL/dg)* q
                    fclose(Fp_mu2);                                             // Close the binary file for mu2
                }

                // Hessian-vector product assembly
                MPI_Barrier(MPI_COMM_WORLD);
                assemble_kernel(xi_c_src, xi_c_bat, xi_c);                      // Velocity (c) part
                assemble_kernel(xi_g_src, xi_g_bat, xi_g);                      // Attenuation (gamma) part
            }
            inter_nu_H2(cg_p_c, cg_p_g, H2_cc, H2_cg, H2_gg, xi_c, xi_g);       // Term 3 of the Hessian-vector product

            // Broadcast Hessian-vector product
            MPI_Bcast(xi_c[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);
            MPI_Bcast(xi_g[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);

            // Wipe the values in the PML sponges
            wipe_sponge(nx, nz, n_pml, xi_c, xi_c);
            wipe_sponge(nx, nz, n_pml, xi_g, xi_g);
            
            proc_CG();                                              // Post-processing to update delta_m
            if (oip) {
                write_mas_dat(nx * nz, delta_c[0], F_deltac);       // Output delta_m (velocity part)
                write_mas_dat(nx * nz, delta_g[0], F_deltag);       // Output delta_m (attenuation part)
            }

            if (ilconverged & (il_max - iter_il - 1 > 0)) {
                write_zeros(nx * nz * (il_max - iter_il - 1), F_deltac);
                write_zeros(nx * nz * (il_max - iter_il - 1), F_deltag);
                MPI_Barrier(MPI_COMM_WORLD);
                break;
            }
        }

        // Smoothing search direction
        if (usesmo) {
            apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, delta_c, delta_c);
            apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, delta_g, delta_g);
        }

        // Apply horizontal (k-domain low-pass) filter
        if (usehorf) {
            apply_kfilter(nx, nz, horfilter, delta_c, delta_c);
            apply_kfilter(nx, nz, horfilter, delta_g, delta_g);
        }

        // Broadcast the search direction
        MPI_Bcast(delta_c[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);
        MPI_Bcast(delta_g[0], nx * nz, MPI_FLOAT, 0, MPI_COMM_WORLD);

        if (oip) {
            write_mas_dat(nx * nz, delta_c[0], F_Hdc);              // Output velocity (c) update direction 
            write_mas_dat(nx * nz, delta_g[0], F_Hdg);              // Output attenuation (gamma) update direction
        }

        /*-------------------------------------------------------------------------------------------------------------
        *  Line search:
        *       > Born modeling of velocity perturbation (finite difference)
        *       > Born modeling of attenuation perturbation (finite difference)
        *       > BMPSLC (Born-based multiparameter step length computation)
        *       > Determine convergence and update model
        -------------------------------------------------------------------------------------------------------------*/

        if (pid == 0 && verb)   print_iter_mod(1);      // Print iteration module
        maxabs2d(nx, nz, delta_c, &dc_max);             // Find the maximum abs. value of the update direction (c)
        maxabs2d(nx, nz, delta_g, &dg_max);             // Find the maximum abs. value of the update direction (gamma)
        memset(c_ls, 0, 6 * sizeof(float));             // Initialize line search linear system (assembled)
        copy_array_2d(nx, nz, c,   c_bak);              // Back up the current velocity (c) model
        copy_array_2d(nx, nz, gam, gam_bak);            // Back up the current attenuation (gamma) model

        for (i_batch = 0; i_batch < n_batch; i_batch++) {
            if (pid == 0 && verb)                   print_batch_info(i_batch);
            i_src = n_proc * i_batch + pid;             // Source index
            memset(c_ls_src, 0, 6 * sizeof(float));     // Initialize line search linear system coef. (each source)

            if (i_src < n_src) {                        // Handle the leftover processes of the last batch
                get_rec_loc();                          // Get the receiver locations for the current source

                /*------------------------------ BORN MODELING (C PERT.) ---------------------------------*/
                update_array_2d(nx, nz, lspertc * c_d / dc_max, c, delta_c, c);         // Velocity (c) perturbation
                low_trim_array_2d(nx, nz, n_pml, c_min, c);                                    // Trim the velocity model
                extrap_sponge(nx, nz, n_pml, c,   c);                                   // Extrapolate the PML sponges
                extrap_sponge(nx, nz, n_pml, gam, gam);                                 // Extrapolate the PML sponges
                setup_visco(nx, nz, f0, c, gam, beta);                                  // Set up wave equation coefficients
                if (pid == 0 && verb && prog)       print_action(10);
                init_wfvar();                                                           // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                                           // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                                     // Update wavefield state variables
                    add_for_src();                                                      // Add additive point source
                    ext_seis();                                                         // Extract synthetic seismograms at the receivers
                }
                mask_syn();                                                             // Apply mask on the synthetic
                gen_src_a();                                                            // Generate the adjoint source
                ext_born(i_batch, ds_pertc, dz_pertc);                                  // Extract Born modeling synthetics
                copy_array_2d(nx, nz, c_bak, c);                                        // Undo velocity (c) perturbation

                /*------------------------------ BORN MODELING (G PERT.) ---------------------------------*/
                update_array_2d(nx, nz, lspertg * g_d / dg_max, gam, delta_g, gam);     // Attenuation (gamma) perturbation
                low_trim_array_2d(nx, nz, n_pml, gam_min, gam);                                // Trim the attenuation model
                extrap_sponge(nx, nz, n_pml, c,   c);                                   // Extrapolate the PML sponges
                extrap_sponge(nx, nz, n_pml, gam, gam);                                 // Extrapolate the PML sponges
                setup_visco(nx, nz, f0, c, gam, beta);                                  // Set up wave equation coefficients
                if (pid == 0 && verb && prog)       print_action(11);
                init_wfvar();                                                           // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                                           // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                                     // Update wavefield state variables
                    add_for_src();                                                      // Add additive point source
                    ext_seis();                                                         // Extract synthetic seismograms at the receivers
                }
                mask_syn();                                                             // Apply mask on the synthetic
                gen_src_a();                                                            // Generate the adjoint source
                ext_born(i_batch, ds_pertg, dz_pertg);                                  // Extract Born modeling synthetics
                copy_array_2d(nx, nz, gam_bak, gam);                                    // Undo attenuation (gamma) perturbation

                ext_c_ls2(i_batch);                                                     // Extract parameters for the line search linear system
            }
            MPI_Barrier(MPI_COMM_WORLD);
            assemble_cls(6, c_ls_src, c_ls_bat, c_ls);                                  // Assemble line search linear system coef.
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
        update_array_2d(nx, nz, lspertc * alpha_c * c_d / dc_max, c,   delta_c, c);     // Update velocity (c) model
        update_array_2d(nx, nz, lspertg * alpha_g * g_d / dg_max, gam, delta_g, gam);   // Update attenuation (gamma) model
        low_trim_array_2d(nx, nz, n_pml, c_min, c);                                            // Trim the velocity (c) model
        low_trim_array_2d(nx, nz, n_pml, gam_min, gam);                                        // Trim the attenuation (gamma) model
        extrap_sponge(nx, nz, n_pml, c,   c);                                           // Extrapolate the PML sponges
        extrap_sponge(nx, nz, n_pml, gam, gam);                                         // Extrapolate the PML sponges
        setup_visco(nx, nz, f0, c, gam, beta);                                          // Set up wave equation coefficients
    }
    MPI_Barrier(MPI_COMM_WORLD);
    write_final2(iter);                                                                 // Output final velocity and attenuation models
}
