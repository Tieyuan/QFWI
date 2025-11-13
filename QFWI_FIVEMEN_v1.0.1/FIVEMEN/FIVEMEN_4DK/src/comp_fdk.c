/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_fdk.c: Finite-difference Frechet kernel computation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/07/2020
--------------------------------------------------------------------------------*/

#include <stdio.h>
#include <math.h>
#include <mpi.h>
#include <rsf.h>
#include <fd.h>

void comp_fdk()
/*< Finite-difference Frechet kernel computation >*/
{
    extern bool verb, prog;
    extern int pid, n_proc, n_batch, nx0, nz0, nx, nz, n_pml, i_src, n_src, it, nt, n_rec, obj;
    extern float dx, dz, dt, f0, fdpertc, fdpertg;
    extern float *gather_buffer;
    extern float **syn, **c, **gam, **g_c, **g_g;
    extern float ***dat, ***beta;
    extern sf_file F_Kc, F_Kg;

    int i_batch, pert_ix, pert_iz, i_pert, n_pert, i_assign;
    float J0, J, K_grid;    

    // Only deal with one single source
    if (n_src != 1)     sf_error("Only deal with single source case!");
    i_src = 0;

    n_pert = nx0 * nz0;                                             // Number of grid points to be perturbed
    n_batch = (ceil)((float)(n_pert) / (float)n_proc);              // Number of batches
    if (pid == 0 && verb)   print_info_fdk();                       // Print info
    init_ker(g_c);                                                  // Initialize velocity kernel
    init_ker(g_g);                                                  // Initialize attenuation kernel

    /*-------------------------------- Simulation of the unperturbed model ------------------------------------*/
    if (pid == 0) {
        if (pid == 0 && verb)               print_batch_info(-1);
        get_rec_loc();                                              // Get the receiver locations for the current source
        init_wfvar();                                               // Initialize wavefield state variables
        for (it = 0; it < nt; it++){                                // Simulation time loop
            if (pid == 0 && verb && prog)   print_progress(it, nt);
            update_wfvar();                                         // Update wavefield state variables
            add_for_src();                                          // Add additive point source
            ext_seis();                                             // Extract synthetic seismograms at the receivers
        }
        meas_res(n_rec, nt, obj, dt, dat[i_src], syn, &J0);         // Measure objective function
    }
    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Bcast(&J0, 1, MPI_FLOAT, 0, MPI_COMM_WORLD);                // Broadcast objective function of the unperturbed model

    /*-------------------------------- Compute velocity (c) Frechet kernel ------------------------------------*/
    for (i_batch = 0; i_batch < n_batch; i_batch++) {
        if (pid == 0 && verb)               print_batch_info(i_batch);
        i_pert = n_proc * i_batch + pid;                            // Perturbation grid points index
        K_grid = 0.;                                                // Zero initialization
        if (i_pert < n_pert) {                                      // Handle the leftover processes of the last batch
            pert_ix = (int)(i_pert / nz0) + n_pml;                  // perturbation grid point coordinate (x)
            pert_iz = i_pert - nz0 * (pert_ix - n_pml) + n_pml;     // perturbation grid point coordinate (z)
            c[pert_ix][pert_iz] += fdpertc;                         // Velocity (c) perturbation
            setup_visco(nx, nz, f0, c, gam, beta);                  // Set up wave equation coefficients
            get_rec_loc();                                          // Get the receiver locations for the current source
            init_wfvar();                                           // Initialize wavefield state variables
            for (it = 0; it < nt; it++){                            // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                     // Update wavefield state variables
                add_for_src();                                      // Add additive point source
                ext_seis();                                         // Extract synthetic seismograms at the receivers
            }
            meas_res(n_rec, nt, obj, dt, dat[i_src], syn, &J);      // Measure objective function
            K_grid = (J - J0) / fdpertc / dx / dz;                  // FD kernel at the current grid point
            c[pert_ix][pert_iz] -= fdpertc;                         // Undo velocity (c) perturbation
        }
        MPI_Barrier(MPI_COMM_WORLD);

        // Gather results from processes and assign values to the Frechet kernel
        MPI_Allgather(&K_grid, 1, MPI_FLOAT, gather_buffer, 1, MPI_FLOAT, MPI_COMM_WORLD);
        if (pid == 0) {
            for (i_assign = 0; i_assign < n_proc; i_assign++) {
                if (i_pert >= n_pert)   break;
                pert_ix = (int)(i_pert / nz0) + n_pml;
                pert_iz = i_pert - nz0 * (pert_ix - n_pml) + n_pml;
                g_c[pert_ix][pert_iz] = gather_buffer[i_assign];
                i_pert += 1;
            }
        }
        MPI_Barrier(MPI_COMM_WORLD);
    }
    if (pid == 0)   write_model(g_c, F_Kc);                         // Write velocity (c) kernel
    MPI_Barrier(MPI_COMM_WORLD);

    /*-------------------------------- Compute attenuation (gamma) Frechet kernel ------------------------------------*/
    for (i_batch = 0; i_batch < n_batch; i_batch++) {
        if (pid == 0 && verb)               print_batch_info(i_batch);
        i_pert = n_proc * i_batch + pid;                            // Perturbation grid points index
        K_grid = 0.;                                                // Zero initialization
        if (i_pert < n_pert) {                                      // Handle the leftover processes of the last batch
            pert_ix = (int)(i_pert / nz0) + n_pml;                  // perturbation grid point coordinate (x)
            pert_iz = i_pert - nz0 * (pert_ix - n_pml) + n_pml;     // perturbation grid point coordinate (z)
            gam[pert_ix][pert_iz] += fdpertg;                       // Attenuation (gamma) perturbation
            setup_visco(nx, nz, f0, c, gam, beta);                  // Set up wave equation coefficients
            get_rec_loc();                                          // Get the receiver locations for the current source
            init_wfvar();                                           // Initialize wavefield state variables
            for (it = 0; it < nt; it++){                            // Time loop
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                update_wfvar();                                     // Update wavefield state variables
                add_for_src();                                      // Add additive point source
                ext_seis();                                         // Extract synthetic seismograms at the receivers
            }
            meas_res(n_rec, nt, obj, dt, dat[i_src], syn, &J);      // Measure objective function
            K_grid = (J - J0) / fdpertg / dx / dz;                  // FD kernel at the current grid point
            gam[pert_ix][pert_iz] -= fdpertg;                       // Undo attenuation (g) perturbation
        }
        MPI_Barrier(MPI_COMM_WORLD);

        // Gather results from processes and assign values to the Frechet kernel
        MPI_Allgather(&K_grid, 1, MPI_FLOAT, gather_buffer, 1, MPI_FLOAT, MPI_COMM_WORLD);
        if (pid == 0) {
            for (i_assign = 0; i_assign < n_proc; i_assign++) {
                if (i_pert >= n_pert)   break;
                pert_ix = (int)(i_pert / nz0) + n_pml;
                pert_iz = i_pert - nz0 * (pert_ix - n_pml) + n_pml;
                g_g[pert_ix][pert_iz] = gather_buffer[i_assign];
                i_pert += 1;
            }
        }
        MPI_Barrier(MPI_COMM_WORLD);
    }
    if (pid == 0)   write_model(g_g, F_Kg);                         // Write attenuation (gamma) kernel
    MPI_Barrier(MPI_COMM_WORLD);
}