/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_iter_index.c: Print iteration index
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/15/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_iter_index(int iter)
/*< Print iteration index >*/
{
    fprintf(stderr, "\n\n-------------------------- ITERATION %4d --------------------------\n", iter);
}