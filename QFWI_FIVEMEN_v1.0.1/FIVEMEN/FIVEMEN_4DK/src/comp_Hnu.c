/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_Hnu.c: Hessian-vector product computation (2nd-order adjoint-state method)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/10/2020
--------------------------------------------------------------------------------*/
#include <math.h>
#include <mpi.h>
#include <fd.h>

void comp_Hnu()
/*< Hessian-vector product computation (2nd-order adjoint-state method) >*/
{
    extern bool verb, prog, srt, gnh;
    extern int nt, n_src, n_proc, n_batch, pid, it, i_src;
    extern float **nuc, **nug, **Hnu_c_src, **Hnu_g_src, **Hnu_c_bat, **Hnu_g_bat, **Hnu_c, **Hnu_g;
    extern float ***s_p, ***s_q, ***s_mu1, ***s_mu2, ***src_2f_p, ***src_2a_p;
    extern sf_file F_Hnuc, F_Hnug;

    int i_batch;
    
    n_batch = (ceil)((float)n_src / (float)n_proc);         // Number of batches
    if (pid == 0 && verb)   print_info_Hnu();               // Print module information
    init_ker(Hnu_c);                                        // Initialize velocity part of Hessian-vector product (assembled)
    init_ker(Hnu_g);                                        // Initialize attenuation part of Hessian-vector product (assembled)

    // Hessian-vectory product computation batch by batch
    for (i_batch = 0; i_batch < n_batch; i_batch++)
    {
        if (pid == 0 && verb)                   print_batch_info(i_batch);
        i_src = n_proc * i_batch + pid;                     // Source index
        init_ker(Hnu_c_src);                                // Initialize velocity part of Hessian-vector product (each source)
        init_ker(Hnu_g_src);                                // Initialize attenuation part of Hessian-vector product (each source)

        if (i_src < n_src) {                                // Handle the leftover processes of the last batch
            get_rec_loc();                                  // Get the receiver locations for the current source
            get_rec_srt();                                  // Get the receiver SRT coefficients for the current source
            if (srt)    get_srt_range_src();                // Get the source SRT range

            /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
            if (pid == 0 && verb && prog)       print_action(0);
            init_wfvar();                                   // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                   // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                             // Update wavefield state variables
                add_for_src();                              // Add additive point source
                ext_seis();                                 // Extract synthetic seismograms at the receivers
                ext_snap(s_p);                              // Extract wavefield snapshots
            }
            mask_syn();                                     // Apply mask on the synthetic
            gen_src_a();                                    // Generate the adjoint source
            
            /*-------------------------------- ADJOINT SIMULATION ------------------------------------*/
            if (pid == 0 && verb && prog)       print_action(1);
            init_wfvar();                                   // Initialize wavefield state variables
            for (it = 0; it < nt; it++) {                   // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                             // Update wavefield state variables
                add_adj_src();                              // Add adjoint sources
                ext_snap(s_q);                              // Extract wavefield snapshots
            }

            /*---------------------------- 2ND-ORDER FORWARD SIMULATION ------------------------------*/
            gen_src_2f(nuc, nug);                           // Generate the 2nd-order forward source
            if (pid == 0 && verb && prog)       print_action(4);
            init_wfvar();
            for (it = 0; it < nt; it++) {                   // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                             // Update wavefield state variables
                add_wf_src(src_2f_p);                       // Add wavefield-type source
                ext_snap(s_mu2);                            // Extract wavefield snapshots
            }

            /*---------------------------- 2ND-ORDER ADJOINT SIMULATION ------------------------------*/
            gen_src_2a(nuc, nug);                           // Generate the 2nd-order adjoint source
            if (pid == 0 && verb && prog)       print_action(6);
            init_wfvar();
            for (it = 0; it < nt; it++) {                   // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                             // Update wavefield state variables
                add_wf_src(src_2a_p);                       // Add wavefield-type source
                ext_snap(s_mu1);                            // Extract wavefield snapshots
            }

            /*--------------------------- WAVEFIELD INTERACTION (TERM 1) -----------------------------*/
            if (pid == 0 && verb && prog)       print_action(7);
            for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                inter_q_dLdmp(s_p, s_mu1, Hnu_c_src, Hnu_g_src);
            }

            /*--------------------------- WAVEFIELD INTERACTION (TERM 2) -----------------------------*/
            if (!gnh) {
                if (pid == 0 && verb && prog)       print_action(8);
                for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                    if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                    inter_p_dLdmaq(s_mu2, s_q, Hnu_c_src, Hnu_g_src);
                }

            /*--------------------------- WAVEFIELD INTERACTION (TERM 3) -----------------------------*/
                if (pid == 0 && verb && prog)       print_action(9);
                for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                    if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                    inter_nu_q_d2Ldm2p(nuc, nug, s_p, s_q, Hnu_c_src, Hnu_g_src);
                }
            }
        }

        // Hessian-vector product assembly
        MPI_Barrier(MPI_COMM_WORLD);
        assemble_kernel(Hnu_c_src, Hnu_c_bat, Hnu_c);       // Velocity (c) part
        assemble_kernel(Hnu_g_src, Hnu_g_bat, Hnu_g);       // Attenuation (gamma) part
    }

    // Output Hessian-vector product
    if (pid == 0)   write_model(Hnu_c, F_Hnuc);             // Write velocity (c) part
    if (pid == 0)   write_model(Hnu_g, F_Hnug);             // Write attenuation (gamma) part
    MPI_Barrier(MPI_COMM_WORLD);
}