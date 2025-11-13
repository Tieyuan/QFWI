/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_info_fdp.c: Print information (finite difference Hessian-vectory product)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/07/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_info_fdp()
/*< Print information (Finite-difference Hessian-vector product) >*/
{
    extern int n_proc, n_th, n_src, n_batch;

    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "#                   FIVEMEN                   #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "# MODULE: FINITE DIFFFERENCE H NU             #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "# PROCESS NUMBER:      %10d             #\n", n_proc);
    fprintf(stderr, "# THREADS PER PROCESS: %10d             #\n", n_th);
    fprintf(stderr, "# SOURCE NUMBER:       %10d             #\n", n_src);
    fprintf(stderr, "# BATCH NUMBER:        %10d             #\n", n_batch);
    fprintf(stderr, "# BATCH SIZE:          %10d             #\n", n_proc);
    fprintf(stderr, "###############################################\n");
}