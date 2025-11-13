/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_fdp.c: Finite-difference Hessian-vector product computation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/11/2020
--------------------------------------------------------------------------------*/
#include <math.h>
#include <mpi.h>
#include <fd.h>

void comp_fdp()
/*< Finite-difference Hessian-vector product computation >*/
{
    extern bool verb, prog, srt, Qcom, lp;
    extern int nx, nz, nt, n_src, n_proc, n_batch, pid, it, i_src;
    extern float dx, dz, f0, c_d, g_d, swp, swa;
    extern float **c, **gam, **nuc, **nug, \
                 **g_c_src, **g_g_src, **Hnu_c_src, **Hnu_g_src, **Hnu_c_bat, **Hnu_g_bat, **Hnu_c, **Hnu_g;
    extern float ***beta, ***s_p, ***s_q;
    extern sf_file F_Hnuc, F_Hnug;

    int i_batch;
    
    n_batch = (ceil)((float)n_src / (float)n_proc);                 // Number of batches
    if (pid == 0 && verb)   print_info_fdp();                       // Print module information
    init_ker(Hnu_c);                                                // Initialize velocity part of Hessian-vectory product (each source)
    init_ker(Hnu_g);                                                // Initialize attenuation part of Hessian-vectory product (each source)

    // Hessian-vector product computation batch by batch
    for (i_batch = 0; i_batch < n_batch; i_batch++)
    {
        if (pid == 0 && verb)                   print_batch_info(i_batch);
        i_src = n_proc * i_batch + pid;                             // Source index
        init_ker(Hnu_c_src);                                        // Initialize velocity part of Hessian-vector product (each source)
        init_ker(Hnu_g_src);                                        // Initialize attenuation part of Hessian-vector product (each source)

        if (i_src < n_src) {                                        // Handle the leftover processes of the last batch
            get_rec_loc();                                          // Get the receiver locations for the current source
            get_rec_srt();                                          // Get the receiver SRT coefficients for the current source
            if (srt)    get_srt_range_src();                        // Get the source SRT range

            /*-------------------------------- KERNELS OF THE ORIGINAL MODEL ------------------------------------*/
            init_ker(g_c_src);                                      // Initialize velocity kernel
            init_ker(g_g_src);                                      // Initialize attenuation kernel

            // Forward simulation
            if (pid == 0 && verb && prog)       print_action(0);    // Forward simulation
            init_wfvar();                                           // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                           // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                     // Update wavefield state variables
                add_for_src();                                      // Add additive point source
                ext_seis();                                         // Extract synthetic seismograms at the receivers
                ext_snap(s_p);                                      // Extract wavefield snapshots
            }
            mask_syn();                                             // Apply mask on the synthetic
            gen_src_a();                                            // Generate the adjoint source

            // Q-compensated forward simulation
            if (Qcom) {
                if (pid == 0 && verb && prog)       print_action(12);
                swp = 1.; swa = -1.; lp = true;                     // Q-compensation manipulation
                init_wfvar();                                       // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                       // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                 // Update wavefield state variables
                    add_for_src();                                  // Add additive point source
                    ext_seis();                                     // Extract synthetic seismograms at the receivers
                    ext_snap(s_p);                                  // Extract wavefield snapshots
                }
                swp = 1.; swa = 1.; lp = false;                     // Turn-off Q-compensation manipulation
            }

            // Adjoint simulation
            if (pid == 0 && verb && prog)       print_action(1);    // Adjoint simulation
            if (Qcom)   {swp = 1.; swa = -1.; lp = true;}           // Q-compensation manipulation
            init_wfvar();                                           // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                           // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                     // Update wavefield state variables
                add_adj_src();                                      // Add adjoint sources
                ext_snap(s_q);                                      // Extract wavefield snapshots
            }
            swp = 1.; swa = 1.; lp = false;                         // Turn-off Q-compensation manipulation

            // Wavefield interaction
            if (pid == 0 && verb && prog)       print_action(2);    // Wavefield interaction
            for (it = 1; it < nt - 1; it++) {                       // Time loop
                if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                inter_q_dLdmp(s_p, s_q, g_c_src, g_g_src);          // Wavefield interaction
            }

            update_array_2d(nx, nz, -1 / dx / dz, Hnu_c_src, g_c_src, Hnu_c_src);     // Update Hessian-vector product (velocity)
            update_array_2d(nx, nz, -1 / dx / dz, Hnu_g_src, g_g_src, Hnu_g_src);     // Update Hessian-vector product (attenuation)

            /*-------------------------------- KERNELS OF THE PERTURBED MODEL ------------------------------------*/
            init_ker(g_c_src);                                      // Initialize velocity kernel
            init_ker(g_g_src);                                      // Initialize attenuation kernel
            update_array_2d(nx, nz, c_d, c,   nuc, c);              // Perturb velocity model
            update_array_2d(nx, nz, g_d, gam, nug, gam);            // Perturb attenuation model
            setup_visco(nx, nz, f0, c, gam, beta);                  // Set up wave equation coefficients
            setup_c_dLdm();                                         // Set up the interaction coefficients

            // Forward simulation
            if (pid == 0 && verb && prog)       print_action(4);    // Forward simulation
            init_wfvar();                                           // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                           // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                     // Update wavefield state variables
                add_for_src();                                      // Add additive point source
                ext_seis();                                         // Extract synthetic seismograms at the receivers
                ext_snap(s_p);                                      // Extract wavefield snapshots
            }
            mask_syn();                                             // Apply mask on the synthetic
            gen_src_a();                                            // Generate the adjoint source

            // Q-compensated forward simulation
            if (Qcom) {
                if (pid == 0 && verb && prog)       print_action(12);
                swp = 1.; swa = -1.; lp = true;                     // Q-compensation manipulation
                init_wfvar();                                       // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                       // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                                 // Update wavefield state variables
                    add_for_src();                                  // Add additive point source
                    ext_seis();                                     // Extract synthetic seismograms at the receivers
                    ext_snap(s_p);                                  // Extract wavefield snapshots
                }
                swp = 1.; swa = 1.; lp = false;                     // Turn-off Q-compensation manipulation
            }

            // Adjoint simulation
            if (pid == 0 && verb && prog)       print_action(6);    // Adjoint simulation
            if (Qcom)   {swp = 1.; swa = -1.; lp = true;}           // Q-compensation manipulation
            init_wfvar();                                           // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                           // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                     // Update wavefield state variables
                add_adj_src();                                      // Add adjoint sources
                ext_snap(s_q);                                      // Extract wavefield snapshots
            }
            swp = 1.; swa = 1.; lp = false;                         // Turn-off Q-compensation manipulation

            // Wavefield interaction
            if (pid == 0 && verb && prog)       print_action(2);    // Wavefield interaction
            for (it = 1; it < nt - 1; it++) {                       // Time loop
                if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                inter_q_dLdmp(s_p, s_q, g_c_src, g_g_src);          // Wavefield interaction
            }

            update_array_2d(nx, nz, -c_d, c,   nuc, c);             // Undo velocity model perturbation
            update_array_2d(nx, nz, -g_d, gam, nug, gam);           // Undo attenuation model perturbation
            setup_visco(nx, nz, f0, c, gam, beta);                  // Set up wave equation coefficients
            setup_c_dLdm();                                         // Set up the interaction coefficients

            update_array_2d(nx, nz, 1 / dx / dz, Hnu_c_src, g_c_src, Hnu_c_src);    // Update Hessian-vector product (velocity)
            update_array_2d(nx, nz, 1 / dx / dz, Hnu_g_src, g_g_src, Hnu_g_src);    // Update Hessian-vector product (attenuation)
        }

        // Hessian-vector product assembly
        MPI_Barrier(MPI_COMM_WORLD);
        assemble_kernel(Hnu_c_src, Hnu_c_bat, Hnu_c);               // Velocity (c) part
        assemble_kernel(Hnu_g_src, Hnu_g_bat, Hnu_g);               // Attenuation (gamma) part
    }

    // Output Hessian-vector product
    if (pid == 0)   write_model(Hnu_c, F_Hnuc);                     // Write velocity (c) part
    if (pid == 0)   write_model(Hnu_g, F_Hnug);                     // Write attenuation (gamma) part
    MPI_Barrier(MPI_COMM_WORLD);
}