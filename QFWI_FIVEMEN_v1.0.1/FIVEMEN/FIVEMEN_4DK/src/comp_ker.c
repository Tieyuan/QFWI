/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_ker.c: Frechet kernel computation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/02/2020
--------------------------------------------------------------------------------*/
#include <math.h>
#include <mpi.h>
#include <fd.h>

void comp_ker()
/*< Frechet kernel computation >*/
{
    extern bool verb, prog, snap, srt, Qcom, usegmask, lp, usesmo;
    extern int nt, nsdt, n_src, n_proc, n_batch, pid, it, i_src, nx, nz, nrx_gf, nrz_gf;
    extern float swp, swa;
    extern float **p, **g_c_src, **g_g_src, **g_c_bat, **g_g_bat, **g_c, **g_g, **gf;
    extern float ***s_p, ***s_q, ****s_ker;
    extern sf_file F_Kc, F_Kg, F_snap;

    int i_batch;
    
    n_batch = (ceil)((float)n_src / (float)n_proc);             // Number of batches
    if (pid == 0 && verb)   print_info_ker();                   // Print module information
    init_ker(g_c);                                              // Initialize velocity kernel (assembled)
    init_ker(g_g);                                              // Initialize attenuation kernel (assembled)

    // Kernel computation batch by batch
    for (i_batch = 0; i_batch < n_batch; i_batch++)
    {
        if (pid == 0 && verb)                   print_batch_info(i_batch);
        i_src = n_proc * i_batch + pid;                         // Source index
        init_ker(g_c_src);                                      // Initialize velocity kernel (each source)
        init_ker(g_g_src);                                      // Initialize attenuation kernel (each source)

        if (i_src < n_src) {                                    // Handle the leftover processes of the last batch
            get_rec_loc();                                      // Get the receiver locations for the current source
            get_rec_srt();                                      // Get the receiver SRT coefficients for the current source
            if (srt)    get_srt_range_src();                    // Get the source SRT range

            /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
            if (pid == 0 && verb && prog)       print_action(0);
            swp = 1.; swa = 1.; lp = false;                     // Default simulation parameters
            init_wfvar();                                       // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                       // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                 // Update wavefield state variables
                add_for_src();                                  // Add additive point source
                ext_seis();                                     // Extract synthetic seismograms at the receivers
                ext_snap(s_p);                                  // Extract wavefield snapshots
                if(snap && (it % nsdt == 0)) {
                    ext_snap_for(it / nsdt, p, s_ker[0]);       // Extract wavefield snapshot for outputs
                }
            }
            mask_syn();                                         // Apply mask on the synthetic
            gen_src_a();                                        // Generate the adjoint source

            /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
            if (Qcom) {
                if (pid == 0 && verb && prog)       print_action(12);
                swp = 1.; swa = -1.; lp = true;                 // Q-compensation manipulation
                init_wfvar();                                   // Initialize wavefield state variables
                for (it = 0; it < nt; it++) {                   // Time loop
                    if (pid == 0 && verb && prog)   print_progress(it, nt);
                    update_wfvar();                             // Update wavefield state variables
                    add_for_src();                              // Add additive point source
                    ext_seis();                                 // Extract synthetic seismograms at the receivers
                    ext_snap(s_p);                              // Extract wavefield snapshots
                    if(snap && (it % nsdt == 0)) {
                        ext_snap_for(it / nsdt, p, s_ker[0]);   // Extract wavefield snapshot for outputs
                    }
                }
                swp = 1.; swa = 1.; lp = false;                 // Turn-off Q-compensation manipulation
            }

            /*-------------------------------- ADJOINT SIMULATION ------------------------------------*/
            if (pid == 0 && verb && prog)       print_action(1);
            if (Qcom)   {swp = 1.; swa = -1.; lp = true;}               // Q-compensation manipulation
            init_wfvar();                                               // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                               // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                         // Update wavefield state variables
                add_adj_src();                                          // Add adjoint sources
                ext_snap(s_q);                                          // Extract wavefield snapshots
                if(snap && ((nt - it - 1) % nsdt == 0)) {
                    ext_snap_for((nt - it - 1) / nsdt, p, s_ker[1]);    // Extract wavefield snapshot for outputs
                }
            }
            swp = 1.; swa = 1.; lp = false;                             // Turn-off Q-compensation manipulation

            /*------------------------------- WAVEFIELD INTERACTION ----------------------------------*/
            if (pid == 0 && verb && prog)       print_action(2);
            for (it = 1; it < nt - 1; it++) {                   // Time loop
                if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                inter_q_dLdmp(s_p, s_q, g_c_src, g_g_src);      //! Wavefield interaction
                if(snap && (it % nsdt == 0)) {
                    ext_snap_for(it / nsdt, g_c_src, s_ker[2]); // Extract interaction-field snapshot for outputs (c)
                    ext_snap_for(it / nsdt, g_g_src, s_ker[3]); // Extract interaction-field snapshot for outputs (gamma)
                }
            }
            if (srt) {                                          // Apply SRT to the gradient
                apply_srt_K(g_c_src);
                apply_srt_K(g_g_src);
            }
            // if (usegmask) {                                 // Apply gradient mask
            //     mask_grad(g_c_src);
            //     mask_grad(g_g_src);
            // }

            // Output snapshot
            if (snap)   write_dis_dat(i_batch, nx * nz * nsdt * 4, s_ker[0][0][0], F_snap);
        }

        // Kernel assembly
        MPI_Barrier(MPI_COMM_WORLD);
        assemble_kernel(g_c_src, g_c_bat, g_c);                 // Velocity (c) kernel
        assemble_kernel(g_g_src, g_g_bat, g_g);                 // Attenuation (gamma) kernel
    }

    // Kernel smoothing
    if (usesmo) {
        apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, g_c, g_c);
        apply_gf_smoothing(nrx_gf, nrz_gf, nx, nz, gf, g_g, g_g);
    }
    
    // Gradient mask
    if (usegmask) {
        mask_grad(g_c);
        mask_grad(g_g);
    }

    // Output Frechet kernels
    if (pid == 0)   write_model(g_c, F_Kc);                     // Write velocity (c) kernel
    if (pid == 0)   write_model(g_g, F_Kg);                     // Write attenuation (gamma) kernel
    MPI_Barrier(MPI_COMM_WORLD);

}
