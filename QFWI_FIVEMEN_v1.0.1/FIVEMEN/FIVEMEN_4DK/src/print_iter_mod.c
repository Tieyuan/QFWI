/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_iter_mod.c: Print iteration module
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/15/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_iter_mod(int i_mod)
/*< Print iteration module >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      i_mod: index of the iteration module
     *              0 - Gradient computation
     *              1 - Line search
     *              2 - CG inner loop
    ----------------------------------------------------------------------------*/

    switch (i_mod) {

        case 0:
            fprintf(stderr, "\nGRADIENT COMPUTATION .......................\n");
            break;

        case 1:
            fprintf(stderr, "\nLINE SEARCH ................................\n");
            break;

        case 2:
            fprintf(stderr, "\nCG INNER LOOP ..............................\n");
            break;
    }
}