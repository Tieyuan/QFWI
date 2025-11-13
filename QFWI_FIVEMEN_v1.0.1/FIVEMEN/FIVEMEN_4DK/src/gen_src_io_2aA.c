/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_io_2aA.c: Generate part A of the 2nd-order adjoint source (with mu2 loaded from disk)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/

#include <stdio.h>
#include <rsf.h>
#include <fd.h>

void gen_src_io_2aA(FILE *Fp_mu2)
/*< Generate part A of the 2nd-order adjoint source (with mu2 loaded from disk) >*/
{
    /*----------------------------------------------------------------------------
     *  L* mu1 = < mu2, d^2J/dp^2 >_U
    ----------------------------------------------------------------------------*/

    extern int nt, nx, nz, it, n_rec, obj;
    extern int *ix_rec, *iz_rec;
    extern float **src_2, **Pp;

    int ix, i_rec;

    if (it == 0)    return;

    // Load mu2 from disk
    fseek(Fp_mu2, sizeof(float) * nx * nz * (nt - it), SEEK_SET);   // Move the pointer
    for (ix = 0; ix < nx; ix++) {                                   // Read mu2
        fread(Pp[ix], sizeof(float), nz, Fp_mu2);
    }

    switch (obj)
    {
        case 1:     // Waveform
        // L* mu1 = R* R mu2
            for (i_rec = 0; i_rec < n_rec; i_rec++) {

                if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                    continue;
                }

                src_2[ix_rec[i_rec]][iz_rec[i_rec]] += Pp[ix_rec[i_rec]][iz_rec[i_rec]];
            }
            break;
        case 2:     // Traveltime
            fprintf(stderr, "TODO\n");
            exit(0);
        case 3:     // Amplitude
            fprintf(stderr, "TODO\n");
            exit(0);
    }
}