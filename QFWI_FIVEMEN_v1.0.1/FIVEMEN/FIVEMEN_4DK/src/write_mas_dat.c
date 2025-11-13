/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_mas_dat.c: Write data from the master process
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/10/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void write_mas_dat(int n_dat, float *dat, sf_file F_out)
/*< Write data from the master process >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      n_dat:   size of data
     *      dat:     pointer to the head of the distributed data
     *      F_out:   output file
    ----------------------------------------------------------------------------*/

    extern int pid;
    if (pid == 0)   sf_floatwrite(dat, n_dat, F_out);      // Output data from the Process 0
}