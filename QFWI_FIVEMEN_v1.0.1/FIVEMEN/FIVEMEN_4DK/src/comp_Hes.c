/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_Hes.c: Hessian matrix computation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/11/2020
--------------------------------------------------------------------------------*/
#include <math.h>
#include <mpi.h>
#include <fd.h>

void comp_Hes()
/*< Hessian matrix computation >*/
{
    extern bool verb, prog, srt, gnh;
    extern int nt, nx, nz, n_src, nx0, nz0, n_proc, n_batch, n_pml, pid, it, i_src;
    // extern int nt, n_src, n_proc, n_batch, pid, it, i_src;
    extern float nuc_Hes, nug_Hes;
    extern float **nuc, **nug, **Hnu_c, **Hnu_g;
    // extern float **nuc, **nug, **Hnu_c_src, **Hnu_g_src, **Hnu_c_bat, **Hnu_g_bat, **Hnu_c, **Hnu_g;
    extern float ***s_p, ***s_q, ***s_mu1, ***s_mu2, ***src_2f_p, ***src_2a_p;
    extern sf_file F_Hescc, F_Hesgc, F_Hescg, F_Hesgg;
    // extern sf_file F_Hnuc, F_Hnug;

    // bool c_g_switch = true;     // true: velocity scatterer; false: attenuation scatterer
    int n_grid, i_batch, i_nu, nu_ix, nu_iz, ix, iz;

    n_grid = nx0 * nz0;
    n_batch = (ceil)((float)(n_grid) / (float)n_proc);              // Number of batches
    if (pid == 0 && verb)   print_info_Hes();                       // Print info

    // Compute the Hessian matrix source by source
    for (i_src = 0; i_src < n_src; i_src++)
    {
        if (pid == 0 && verb)   fprintf(stderr, "\n###### SOURCE %.4d / %.4d\n", i_src + 1, n_src);
        get_rec_loc();                                  // Get the receiver locations for the current source
        get_rec_srt();                                  // Get the receiver SRT coefficients for the current source
        if (srt)    get_srt_range_src();                // Get the source SRT range

        /*-------------------------------- FORWARD SIMULATION ------------------------------------*/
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
        MPI_Barrier(MPI_COMM_WORLD);

        /*-------------------------------- ADJOINT SIMULATION ------------------------------------*/
        init_wfvar();                                   // Initialize wavefield state variables
        for (it = 0; it < nt; it++) {                   // Time loop
            if (pid == 0 && verb && prog)   print_progress(it, nt);
            update_wfvar();                             // Update wavefield state variables
            add_adj_src();                              // Add adjoint sources
            ext_snap(s_q);                              // Extract wavefield snapshots
        }
        MPI_Barrier(MPI_COMM_WORLD);

        ////////////////////////////////////////////////////////////////////////////////////////////////////////////
        /* Loop over each grid point to be the nu (velocity) */
        for (i_batch = 0; i_batch < n_batch; i_batch++) {
            if (pid == 0 && verb)               print_batch_info(i_batch);

            i_nu = n_proc * i_batch + pid;      // Index of the grid point as the scatterer
            if (i_nu < n_grid) {                // Handle the leftover processes of the last batch

                /*----------------------------- GENERATE NU (VELOCITY) ---------------------------------*/
                init_ker(nuc);                  // Zero initialization of the scatterer (velocity)
                init_ker(nug);                  // Zero initialization of the scatterer (attenuation)
                nu_ix = (int)(i_nu / nz0) + n_pml;                  // perturbation grid point coordinate (x)
                nu_iz = i_nu - nz0 * (nu_ix - n_pml) + n_pml;     // perturbation grid point coordinate (z)
                nuc[nu_ix][nu_iz] = nuc_Hes;    // Velocity scatterer
                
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
                init_ker(Hnu_c);                // Zero initialization of H nu (velocity part)
                init_ker(Hnu_g);                // Zero initialization of H nu (velocity part)
                if (pid == 0 && verb && prog)       print_action(7);
                for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                    if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                    inter_q_dLdmp(s_p, s_mu1, Hnu_c, Hnu_g);
                }

                /*--------------------------- WAVEFIELD INTERACTION (TERM 2) -----------------------------*/
                if (!gnh) {
                    if (pid == 0 && verb && prog)       print_action(8);
                    for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                        if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                        inter_p_dLdmaq(s_mu2, s_q, Hnu_c, Hnu_g);
                    }

                /*--------------------------- WAVEFIELD INTERACTION (TERM 3) -----------------------------*/
                    if (pid == 0 && verb && prog)       print_action(9);
                    for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                        if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                        inter_nu_q_d2Ldm2p(nuc, nug, s_p, s_q, Hnu_c, Hnu_g);
                    }
                }

                for (ix = 0; ix < nx; ix++) {
                    for (iz = 0; iz < nz; iz++) {
                        Hnu_c[ix][iz] = Hnu_c[ix][iz] / nuc_Hes;
                        Hnu_g[ix][iz] = Hnu_g[ix][iz] / nuc_Hes;
                    }
                }
            }

            MPI_Barrier(MPI_COMM_WORLD);
            write_Hes_col(i_batch, F_Hescc, F_Hesgc);
        }


        ////////////////////////////////////////////////////////////////////////////////////////////////////////////
        /* Loop over each grid point to be the nu (attenuation) */
        for (i_batch = 0; i_batch < n_batch ;i_batch++) {
            if (pid == 0 && verb)               print_batch_info(i_batch);

            i_nu = n_proc * i_batch + pid;      // Index of the grid point as the scatterer
            if (i_nu < n_grid) {                // Handle the leftover processes of the last batch

                /*----------------------------- GENERATE NU (VELOCITY) ---------------------------------*/
                init_ker(nuc);                  // Zero initialization of the scatterer (velocity)
                init_ker(nug);                  // Zero initialization of the scatterer (attenuation)
                nu_ix = (int)(i_nu / nz0) + n_pml;                  // perturbation grid point coordinate (x)
                nu_iz = i_nu - nz0 * (nu_ix - n_pml) + n_pml;     // perturbation grid point coordinate (z)
                nug[nu_ix][nu_iz] = nug_Hes;    // Velocity scatterer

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
                init_ker(Hnu_c);                // Zero initialization of H nu (velocity part)
                init_ker(Hnu_g);                // Zero initialization of H nu (velocity part)
                if (pid == 0 && verb && prog)       print_action(7);
                for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                    if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                    inter_q_dLdmp(s_p, s_mu1, Hnu_c, Hnu_g);
                }

                /*--------------------------- WAVEFIELD INTERACTION (TERM 2) -----------------------------*/
                if (!gnh) {
                    if (pid == 0 && verb && prog)       print_action(8);
                    for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                        if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                        inter_p_dLdmaq(s_mu2, s_q, Hnu_c, Hnu_g);
                    }

                    /*--------------------------- WAVEFIELD INTERACTION (TERM 3) -----------------------------*/
                    if (pid == 0 && verb && prog)       print_action(9);
                    for (it = 1; it < nt - 1; it++) {               // Time loop for the wavefield interaction
                        if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);
                        inter_nu_q_d2Ldm2p(nuc, nug, s_p, s_q, Hnu_c, Hnu_g);
                    }
                }

                for (ix = 0; ix < nx; ix++) {
                    for (iz = 0; iz < nz; iz++) {
                        Hnu_c[ix][iz] = Hnu_c[ix][iz] / nuc_Hes;
                        Hnu_g[ix][iz] = Hnu_g[ix][iz] / nuc_Hes;
                    }
                }
            }

            MPI_Barrier(MPI_COMM_WORLD);
            write_Hes_col(i_batch, F_Hescg, F_Hesgg);
        }
    }
}