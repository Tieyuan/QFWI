/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  det_con2.c: Determine whether the inversion is converged with step length
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 10/06/2021
--------------------------------------------------------------------------------*/
#include <mpi.h>
#include <rsf.h>

void det_con2()
/*< Determine whether the inversion is converged with step length >*/
{
    extern bool converged, verb, upc, upg;
    extern int pid;
    extern float alpha_c, alpha_g, lspertc, lspertg, dc_tol, dg_tol;

    bool conv_c, conv_g;
    
    if (pid == 0) {
        conv_c = fabs(lspertc * alpha_c) < dc_tol;
        conv_g = fabs(lspertg * alpha_g) < dg_tol;
        if (upc && upg) {
            converged = conv_c && conv_g;
        }
        else if (upc && (!upg)) {
            converged = conv_c;
        }
        else if ((!upc) && upg) {
            converged = conv_g;
        }
    }
    MPI_Bcast(&converged, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (converged && pid == 0 && verb) {
        fprintf(stderr, "\n\n----------------------- INVERSION CONVERGED -----------------------\n");
    }
}