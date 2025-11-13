/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_iter_summary.c: Print iteration summary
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

void print_iter_summary()
/*< Print iteration summary >*/
{
    extern bool mscale;
    extern float J, lspertc, lspertg, alpha_c, alpha_g;

    fprintf(stderr, "\nITERATION SUMMARY...........................\n");
    fprintf(stderr, "   OBJECTIVE FUNCTION: %10.3E\n", J);
    if (mscale) {
        fprintf(stderr, "   MAXIMUM C UPDATE:   %10.3f %%\n", lspertc * alpha_c * 100.);
        fprintf(stderr, "   MAXIMUM G UPDATE:   %10.3f %%\n", lspertg * alpha_g * 100.);
    } else {
        fprintf(stderr, "   MAXIMUM C UPDATE:   %10.3f m/s\n", lspertc * alpha_c);
        fprintf(stderr, "   MAXIMUM G UPDATE:   %10.3E \n", lspertg * alpha_g);
    }
}