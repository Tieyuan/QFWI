/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_elapse.c: Print elapsed time
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <stdio.h>

void print_elapse()
/*< Print elapsed time >*/
{
    extern bool verb;
    extern int pid;
    extern double tb, te;
    if (pid == 0 && verb) {
        fprintf(stderr, "\n\n# OPERATION COMPLETE\n");
        fprintf(stderr, "# ELAPSED TIME: %12.4f\n", te - tb);
    }
}