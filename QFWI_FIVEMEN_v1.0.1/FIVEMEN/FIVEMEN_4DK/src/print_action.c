/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_action.c: Print the current action
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/02/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_action(int i_act)
/*< Print the current action >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      i_act: index of the action
     *              0 - Forward
     *              1 - Adjoint
     *              2 - Interaction
    ----------------------------------------------------------------------------*/

    switch (i_act) {
        case 0:
            fprintf(stderr, "\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b FORWARD     |                           ");
            break;
        case 1:
            fprintf(stderr, "\n                            ADJOINT     |                           ");
            break;
        case 2:
            fprintf(stderr, "\n                            INTERACTION |                           ");
            break;
        case 3:
            fprintf(stderr, "\n                            GEN SRC(2F) |                           ");
            break;
        case 4:
            fprintf(stderr, "\n                            FORWARD (2) |                           ");
            break;
        case 5:
            fprintf(stderr, "\n                            GEN SRC(2A) |                           ");
            break;
        case 6:
            fprintf(stderr, "\n                            ADJOINT (2) |                           ");
            break;
        case 7:
            fprintf(stderr, "\n                            HNU (TERM1) |                           ");
            break;
        case 8:
            fprintf(stderr, "\n                            HNU (TERM2) |                           ");
            break;
        case 9:
            fprintf(stderr, "\n                            HNU (TERM3) |                           ");
            break;
        case 10:
            fprintf(stderr, "\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b\b BORN (C)    |                           ");
            break;
        case 11:
            fprintf(stderr, "\n                            BORN (G)    |                           ");
            break;
        case 12:
            fprintf(stderr, "\n                            FORWARD     |                           ");
            break;
    }
}