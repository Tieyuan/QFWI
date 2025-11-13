/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_info_gbi.c: Print information (Gradient-based waveform inversion)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/09/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <stdio.h>

void print_info_gbi()
/*< Print information (Gradient-based waveform inversion) >*/
{
    extern bool mscale;
    extern int n_proc, n_th, n_src, n_batch, iter_max, obj;
    extern float c_d, g_d, dc_tol, dg_tol;

    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "#                   FIVEMEN                   #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "###############################################\n");
    fprintf(stderr, "# MODULE: GRADIENT-BASED WAVEFORM INVERSION   #\n");
    fprintf(stderr, "#                                             #\n");
    fprintf(stderr, "# PROCESS NUMBER:      %10d             #\n", n_proc);
    fprintf(stderr, "# THREADS PER PROCESS: %10d             #\n", n_th);
    fprintf(stderr, "# SOURCE NUMBER:       %10d             #\n", n_src);
    fprintf(stderr, "# BATCH NUMBER:        %10d             #\n", n_batch);
    fprintf(stderr, "# BATCH SIZE:          %10d             #\n", n_proc);
    fprintf(stderr, "# MAX ITERATION:       %10d             #\n", iter_max);
    switch (obj) {
        case 1:
            fprintf(stderr, "# OBJECTIVE FUNCTION:    WAVEFORM             #\n");
            break;
        case 2:
            fprintf(stderr, "# OBJECTIVE FUNCTION:  TRAVELTIME             #\n");
            break;
        case 3:
            fprintf(stderr, "# OBJECTIVE FUNCTION:   AMPLITUDE             #\n");
            break;
        case 4:
            fprintf(stderr, "# OBJECTIVE FUNCTION:    ENVELOPE             #\n");
            break;
        case 6:
            fprintf(stderr, "# OBJECTIVE FUNCTION:    Normalized           #\n");
            break;
    }
    fprintf(stderr, "# SOURCE NUMBER:       %10d             #\n", n_src);
    if (mscale) {
        fprintf(stderr, "# C DEVIATION:         %10.3E m/s         #\n", c_d);
        fprintf(stderr, "# G DEVIATION:         %10.3E             #\n", g_d);
        fprintf(stderr, "# C TOLERANCE:         %10.3f %%           #\n", dc_tol * 100);
        fprintf(stderr, "# G TOLERANCE:         %10.3f %%           #\n", dg_tol * 100);
    }
    else {
        fprintf(stderr, "# C TOLERANCE:         %10.3E m/s         #\n", dc_tol);
        fprintf(stderr, "# G TOLERANCE:         %10.3E             #\n", dg_tol);
    }
    fprintf(stderr, "###############################################\n");
}
