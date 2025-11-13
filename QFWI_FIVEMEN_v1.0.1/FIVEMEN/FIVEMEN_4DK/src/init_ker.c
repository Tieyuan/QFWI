/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  init_ker.c: Initialize kernels
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/03/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void init_ker(float **ker)
/*< Initialize kernels >*/
{
    extern int nx, nz;
    memset(ker[0], 0, nz * nx * sizeof(float));
}