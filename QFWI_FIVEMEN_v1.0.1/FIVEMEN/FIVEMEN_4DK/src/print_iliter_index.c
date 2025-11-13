/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_iliter_index.c: Print inner loop iteration index
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/15/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_iliter_index(int iter)
/*< Print inner loop iteration index >*/
{
    fprintf(stderr, "\n****** INNER LOOP ITER %3d ********\n", iter);
}