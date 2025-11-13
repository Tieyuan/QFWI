/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  assemble_cls.c: Assemble line search coefficients (or any vector) from different processes
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/10/2020
--------------------------------------------------------------------------------*/
#include <mpi.h>

void assemble_cls(int n, float *c_ls_src, float *c_ls_bat, float *c_ls)
/*< Assemble line search coefficients (or any vector) from different processes >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      n:        vector length
     *      c_ls_src: coefficients of each source
     *  Output
     *      c_ls_bat: coefficients of each batch (on Process 0)
     *      c_ls:     assembled coefficients (on Process 0)
    ----------------------------------------------------------------------------*/

    extern int pid;
    int i;

    // Kernel reduction
    MPI_Reduce(c_ls_src, c_ls_bat, n, MPI_FLOAT, MPI_SUM, 0, MPI_COMM_WORLD);

    // Update the assembled kernel
    if (pid == 0) {
        for (i = 0; i < n; i++) {
            c_ls[i] += c_ls_bat[i];
        }
    }
}