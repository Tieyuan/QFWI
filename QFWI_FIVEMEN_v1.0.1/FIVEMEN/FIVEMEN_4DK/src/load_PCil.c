/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_PCil.c: Load the (multiparameter) preconditioner for the CG inner loop
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/02/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void load_PCil()
/*< Load the (multiparameter) preconditioner >*/
{
    extern bool usePCil;
    extern int nx0, nz0, nx, nz, n_pml;
    extern float ***PCil;
    extern sf_file F_PCil;

    int i, ix, iz;
    float ***PCil_in;

    // Allocate memory
    PCil_in = sf_floatalloc3(nz0, nx0, 4);
    PCil = sf_floatalloc3(nz, nx, 4);
    
    if (usePCil) {    // Load preconditioner from files
        // Load the mask
        sf_floatread(PCil_in[0][0], nz0 * nx0 * 4, F_PCil);
        
    } else {        // Default diagonal preconditioner

        memset(PCil_in[0][0], 0, nz * nx * sizeof(float));
        for (ix = 0; ix < nx0; ix++) {
            for (iz = 0; iz < nz0; iz++) {
                PCil_in[0][ix][iz] = 1.;
                PCil_in[3][ix][iz] = 1.;
            }
        }
    }

    // Zero-padding in PML regions
    for (i = 0; i < 4; i++) {
        add_blank_sponge(nx0, nz0, n_pml, PCil_in[i], PCil[i]);
    }

    // Free variable
    free(PCil_in);
}