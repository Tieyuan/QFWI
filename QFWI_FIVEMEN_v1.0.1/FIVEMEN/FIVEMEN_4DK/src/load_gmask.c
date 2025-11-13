/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_gmask.c: Load the gradient mask
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void load_gmask()
/*< Load the gradient mask >*/
{
    extern bool usegmask;
    extern int nx0, nz0, nx, nz, n_pml;
    extern float **gmask;
    extern sf_file F_gmask;

    float **gmask_in;

    if (usegmask) {

        // Allocate memory
        gmask_in = sf_floatalloc2(nz0, nx0);  
        gmask    = sf_floatalloc2(nz, nx);

        // Load the mask
        sf_floatread(gmask_in[0], nz0 * nx0, F_gmask);

        // Zero-padding in PML regions
        add_blank_sponge(nx0, nz0, n_pml, gmask_in, gmask);

        // Free variable
        free(gmask_in);
    }
}