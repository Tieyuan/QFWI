/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_PC.c: Load the (multiparameter) preconditioner
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/06/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void load_PC()
/*< Load the (multiparameter) preconditioner >*/
{
    extern bool usePC, useP4H;
    extern int nx0, nz0, nx, nz, n_pml;
    extern float ***PC;
    extern sf_file F_PC;

    int i, ix, iz;
    float ***PC_in;

    // Allocate memory
    PC_in = sf_floatalloc3(nz0, nx0, 4);
    PC = sf_floatalloc3(nz, nx, 4);
    
    if (usePC || useP4H) {    // Load preconditioner from files
        // Load the mask
        sf_floatread(PC_in[0][0], nz0 * nx0 * 4, F_PC);
        
    } else {        // Default diagonal preconditioner

        memset(PC_in[0][0], 0, nz * nx * sizeof(float));
        for (ix = 0; ix < nx0; ix++) {
            for (iz = 0; iz < nz0; iz++) {
                PC_in[0][ix][iz] = 1.;
                PC_in[3][ix][iz] = 1.;
            }
        }
    }

    // Zero-padding in PML regions
    for (i = 0; i < 4; i++) {
        add_blank_sponge(nx0, nz0, n_pml, PC_in[i], PC[i]);
    }

    // Free variable
    free(PC_in);
}