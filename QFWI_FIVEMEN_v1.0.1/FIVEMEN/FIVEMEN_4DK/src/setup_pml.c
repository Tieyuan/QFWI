/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_pml.c: Set up the PML coefficients
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_pml(bool sg, int nx, int n_pml, float dx, float dt, float pml_alpha, float c_max, float *pml)
/*< Set up the PML coefficients >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      sg:        whether the PML is implemented on the staggered grid or not
     *      nx:        number of grid points on the axis
     *      n_pml:     thickness of the pml sponge (in grid points)
     *      dx:        grid interval
     *      dt:        time interval
     *      pml_alpha: PML parameter (usually set to be 2)
     *      c_max:     reference velocity (maximum of velocity c)
     *  Output
     *      pml:       PML coefficients
    ----------------------------------------------------------------------------*/

    int ix;
    float t, e;  // temp coefficients and exponents

    t = pml_alpha * c_max / dx;

    // Initialize the PML with 1
    for (ix = 0; ix < nx; ix++){
        pml[ix] = 1;
    }

    // Setup the PML sponge coefficients
    if (sg) {
        for (ix = 0; ix < n_pml; ix++){
            e = t * pow(((float)(ix - n_pml) + 0.5) / (float)(-n_pml), 4);
            pml[ix] = exp(-e * dt / 2);
            e = t * pow(((float)(ix + 1) + 0.5) / (float)(n_pml), 4);
            pml[nx - n_pml + ix] = exp(-e * dt / 2);
            }
    } else{
        for (ix = 0; ix < n_pml; ix++){
            e = t * pow((float)(ix - n_pml) / (float)(-n_pml), 4);
            pml[ix] = exp(-e * dt / 2);
            e = t * pow((float)(ix + 1) / (float)(n_pml), 4);
            pml[nx - n_pml + ix] = exp(-e * dt / 2);
        }   
    }
}