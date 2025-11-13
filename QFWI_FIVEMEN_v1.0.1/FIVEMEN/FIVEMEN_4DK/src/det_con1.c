/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  det_con1.c: Determine whether the inversion is converged with obj. function slope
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
#include <fd.h>

void det_con1(int iter)
/*< Determine whether the inversion is converged with obj. function slope >*/
{
    extern bool converged, verb;
    extern int pid, nJ;
    extern float J, J_tol, mJ0;
    extern float *Jlist;

    int iJ;
    float mJ;
    float *x;

    if (pid == 0) {
        // Register the objective function of the current iteration
        if (iter < nJ) {
            Jlist[iter] = J;
        } else {
            for (iJ = 0; iJ < nJ - 1; iJ++) {
                Jlist[iJ] = Jlist[iJ + 1];
            }
            Jlist[nJ - 1] = J;
        }

        // Linear fitting
        if (iter >= nJ - 1) {
            x = sf_floatalloc(nJ);              // Set up iteration-axis (arbitrary)
            for (iJ = 0; iJ < nJ; iJ++) {
                x[iJ] = iJ;
            }
            linear_fitting(nJ, x, Jlist, &mJ);  // Linear fitting
            free(x);
            if (iter == nJ - 1)    mJ0 = mJ;    // Register the first slope
        }        

        // Determine convergence
        if (iter >= nJ) {
            if (mJ > mJ0 * J_tol)   converged = true;
        }
    }

    MPI_Bcast(&converged, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (converged && pid == 0 && verb) {
        fprintf(stderr, "\n\n----------------------- INVERSION CONVERGED -----------------------\n");
    }

}