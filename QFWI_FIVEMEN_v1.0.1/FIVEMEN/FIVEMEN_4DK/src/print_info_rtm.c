/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_info_rtm.c: Print information (Reverse-time migration)
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_info_rtm()
/*< Print information (Reverse-time migration) >*/
{
    extern int n_proc, n_th, n_src, n_batch;

    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "#                   FIVEMEN                   #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "# MODULE: REVERSE-TIME MIGRATION COMPUTATION  #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "# PROCESS NUMBER:      %10d             #\n", n_proc);
    fprintf(stderr, "# THREADS PER PROCESS: %10d             #\n", n_th);
    fprintf(stderr, "# SOURCE NUMBER:       %10d             #\n", n_src);
    fprintf(stderr, "# BATCH NUMBER:        %10d             #\n", n_batch);
    fprintf(stderr, "# BATCH SIZE:          %10d             #\n", n_proc);
    fprintf(stderr, "###############################################\n");
}