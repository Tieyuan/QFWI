/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_model.c: Output model (kernel) to an RSF file
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/03/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void write_model(float **m, sf_file F)
/*< Output model (kernel) to an RSF file >*/
{
    /*----------------------------------------------------------------------------
     *  Input 
     *      m: model (2-D matrix)
     *      F: RSF file
    ----------------------------------------------------------------------------*/

    extern int nx, nz;

    sf_floatwrite(m[0], nz * nx, F);
}