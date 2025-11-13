/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_info_Hes.c: Print information (Hessian matrix computation)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 09/02/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_info_Hes()
/*< Print information (Hessian matrix computation) >*/
{
    extern int n_proc, n_th, nx0, nz0, n_batch, n_src;

    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "#                   FIVEMEN                   #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "# MODULE: FINITE DIFFFERENCE FRECHET KERNEL   #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "# PROCESS NUMBER:      %10d             #\n", n_proc);
    fprintf(stderr, "# THREADS PER PROCESS: %10d             #\n", n_th);
    fprintf(stderr, "# GRID POINT NUMBER:   %10d             #\n", nx0 * nz0);
    fprintf(stderr, "# BATCH NUMBER:        %10d             #\n", n_batch);
    fprintf(stderr, "# SOURCE NUMBER:       %10d             #\n", n_src);
    fprintf(stderr, "###############################################\n");
}