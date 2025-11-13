/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  fivemen_rtm.c: Reverse-time migration
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/

#include <stdio.h>
#include <mpi.h>
#include <omp.h>
#include <rsf.h>
#include <fftw3.h>
#include <globvar.h>
#include <fd.h>

int main(int argc, char* argv[])
{
    /* Madagascar initialization */
    sf_init(argc, argv);

    /* MPI initialization */
    MPI_Init(NULL, NULL);
    MPI_Comm_size(MPI_COMM_WORLD, &n_proc);
    MPI_Comm_rank(MPI_COMM_WORLD, &pid);

    /* Begin time */
    tb = MPI_Wtime();

    /* Read input parameters, input files and output files from stdin */
    read_par_rtm();

    /* OpenMP initialization */
    omp_set_num_threads(n_th);

    /* FFTW initialization */
    fftwf_init_threads();
    fftwf_plan_with_nthreads(n_th);

    /* Load observed data, initial models, source-receiver information, and data mask */
    load_dat();
    load_mod();
    load_rec();
    load_src();
    load_dmask();
    load_gmask();
    mask_dat();

    /* Set up the wavenumber space, FFT variables and the low-pass filter*/
    setup_kspace_ker();
    setup_fft_for();
    setup_lp_filter();

    // Scale media parameters
    scale_par();

    /* Memory allocation for wavefield state variables, adjoint sources and deliverables */
    alloc_wfvar_deliv_rtm();

    /* Set up the output files */
    setup_output_rtm();

    MPI_Barrier(MPI_COMM_WORLD);

    /* Compute Frechet kernel */
    comp_rtm();

    /* Free variables */
    free_var_rtm();

    /* End time and print elapsed time */
    te = MPI_Wtime();
    print_elapse();

    /* Finalize MPI */
    MPI_Finalize();

    /* Finalize madagascar */
    sf_close();

    return 0;
}