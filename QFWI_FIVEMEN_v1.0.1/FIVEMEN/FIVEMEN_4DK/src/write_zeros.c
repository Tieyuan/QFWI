/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_mas_dat.c: Broadcast (and Write) data from the master process
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/02/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>

void write_zeros(int n_zeros, sf_file F_out)
/*< Write zeros from the master process >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      n_dat:   number of zeros
     *      F_out:   output file
    ----------------------------------------------------------------------------*/

    extern int pid;

    float *zeros;
    zeros = sf_floatalloc(n_zeros);
    memset(zeros, 0, n_zeros * sizeof(float));
    
    if (pid == 0)   sf_floatwrite(zeros, n_zeros, F_out);      // Output zeros from the Process 0
    free(zeros);
}