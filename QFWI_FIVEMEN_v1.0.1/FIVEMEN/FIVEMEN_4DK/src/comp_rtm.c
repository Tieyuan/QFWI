/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_rtm.c: Reverse-time migration computation
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/
#include <math.h>
#include <mpi.h>
#include <fd.h>

void comp_rtm()
/*< Reverse-time migration computation >*/
{
    extern bool verb, prog, srt, Qcom, lp, usegmask;
    extern int nt, n_src, n_proc, n_batch, pid, it, i_src;
    extern float swp, swa;
    extern float **img_src, **img_bat, **img;
    extern float ***s_p, ***s_q;
    extern sf_file F_img;

    int i_batch;
    
    n_batch = (ceil)((float)n_src / (float)n_proc);             // Number of batches
    if (pid == 0 && verb)   print_info_rtm();                   // Print module information
    init_ker(img);                                              // Initialize RTM image (assembled)

    // Kernel computation batch by batch
    for (i_batch = 0; i_batch < n_batch; i_batch++)
    {
        if (pid == 0 && verb)                   print_batch_info(i_batch);
        i_src = n_proc * i_batch + pid;                         // Source index
        init_ker(img_src);                                      // Initialize RTM image (assembled)

        if (i_src < n_src) {                                    // Handle the leftover processes of the last batch
            get_rec_loc();                                      // Get the receiver locations for the current source

            /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
            if (Qcom)   {swp = 1.; swa = -1.; lp = true;}       // Q-compensation manipulation
            if (pid == 0 && verb && prog)       print_action(0);
            init_wfvar();                                       // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                       // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                 // Update wavefield state variables
                add_for_src();                                  // Add additive point source
                ext_snap(s_p);                                  // Extract wavefield snapshots
            }
            swp = 1.; swa = 1.; lp = false;                     // Turn-off Q-compensation manipulation
            gen_src_a();                                        // Generate the adjoint source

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
            if (srt)    get_srt_range_src();                    // Get the source SRT range
            for (it = 1; it < nt - 1; it++) {                   // Time loop
                if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                inter_q_p(s_p, s_q, img_src);                   // Cross-correlation imaging condition
                if (usegmask) {                                 // Apply gradient (image) mask
                    mask_grad(img_src);
                }
            }
        }

        // Kernel assembly
        MPI_Barrier(MPI_COMM_WORLD);
        assemble_kernel(img_src, img_bat, img);                 // Migration image
    }

    // Output Frechet kernels
    if (pid == 0)   write_model(img, F_img);                    // Write migration image
    MPI_Barrier(MPI_COMM_WORLD);
}