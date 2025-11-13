/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_info_hbi.c: Print information (Hessian-based waveform inversion)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/16/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_info_hbi()
/*< Print information (Hessian-based waveform inversion) >*/
{
    extern int n_proc, n_th, n_src, n_batch, iter_max, il_max;
    extern float c_d, g_d, dc_tol, dg_tol;

    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "#                   FIVEMEN                   #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "# MODULE: HESSIAN-BASED WAVEFORM INVERSION    #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "# PROCESS NUMBER:      %10d             #\n", n_proc);
    fprintf(stderr, "# THREADS PER PROCESS: %10d             #\n", n_th);
    fprintf(stderr, "# SOURCE NUMBER:       %10d             #\n", n_src);
    fprintf(stderr, "# BATCH NUMBER:        %10d             #\n", n_batch);
    fprintf(stderr, "# BATCH SIZE:          %10d             #\n", n_proc);
    fprintf(stderr, "# MAX ITERATION:       %10d             #\n", iter_max);
    fprintf(stderr, "# MAX INNER ITERATION: %10d             #\n", il_max);
    fprintf(stderr, "# SOURCE NUMBER:       %10d             #\n", n_src);
    fprintf(stderr, "# C DEVIATION:         %10.3E m/s         #\n", c_d);
    fprintf(stderr, "# G DEVIATION:         %10.3E             #\n", g_d);
    fprintf(stderr, "# C TOLERANCE:         %10.3f %%           #\n", dc_tol * 100);
    fprintf(stderr, "# G TOLERANCE:         %10.3f %%           #\n", dg_tol * 100);
    fprintf(stderr, "###############################################\n");
}