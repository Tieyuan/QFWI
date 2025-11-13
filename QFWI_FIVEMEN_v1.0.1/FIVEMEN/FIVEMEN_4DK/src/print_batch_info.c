/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  print_batch_info.c: Print batch information
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void print_batch_info(int i_batch)
/*< Print batch information >*/
{
    extern int n_batch;
    fprintf(stderr, "\n###### BATCH %.4d / %.4d                             ", i_batch + 1, n_batch);
}