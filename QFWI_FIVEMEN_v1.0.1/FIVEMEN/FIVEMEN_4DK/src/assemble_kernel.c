/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  assemble_kernel.c: Assemble kernel from different processes
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/03/2020
--------------------------------------------------------------------------------*/
#include <mpi.h>

void assemble_kernel(float **K_src, float **K_bat, float **K)
/*< Assemble kernel from different processes >*/
{
    /*----------------------------------------------------------------------------
     *  Input 
     *      K_src: kernel of each source
     *  Output
     *      K_bat: kernel of each batch (on Process 0)
     *      K:     assembled kernel (on Process 0)
    ----------------------------------------------------------------------------*/

    extern int nx, nz, pid;
    int ix, iz;

    // Kernel reduction
    MPI_Reduce(K_src[0], K_bat[0], nx * nz, MPI_FLOAT, MPI_SUM, 0, MPI_COMM_WORLD);

    // Update the assembled kernel
    if (pid == 0) {
        #pragma omp parallel for private(ix, iz)
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                K[ix][iz] += K_bat[ix][iz];
            }
        }
    }
}