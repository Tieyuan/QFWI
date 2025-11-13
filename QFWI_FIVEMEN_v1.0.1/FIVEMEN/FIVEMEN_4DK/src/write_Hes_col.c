/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_Hes_col.c: Write columns of the Hessian matrix
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 09/02/2020
--------------------------------------------------------------------------------*/
#include <mpi.h>
#include <rsf.h>

void write_Hes_col(int i_batch, sf_file F_c, sf_file F_g)
/*< Write columns of the Hessian matrix >*/
{
    extern int n_batch, pid, n_proc, nx0, nz0, nx, nz;
    extern float **Hnu_c, **Hnu_g;
    int i_write, n_write;

    // Number of processes to output Hessian columns
    if (i_batch < n_batch - 1)  n_write = n_proc;
    else                        n_write = nx0 * nz0 - (n_batch - 1) * n_proc;       // Handle the last batch

    for (i_write = 0; i_write < n_write; i_write++) {
        if (i_write == 0) {                                                     // Process 0 direct output
            if (pid == 0)   {
                sf_floatwrite(Hnu_c[0], nx * nz, F_c);
                sf_floatwrite(Hnu_g[0], nx * nz, F_g);
            }
            MPI_Barrier(MPI_COMM_WORLD);
        }
        else {
            if (pid == i_write) {                                               // Send data to Process 0
                MPI_Send(Hnu_c[0], nx * nz, MPI_FLOAT, 0, i_write, MPI_COMM_WORLD);
                MPI_Send(Hnu_g[0], nx * nz, MPI_FLOAT, 0, i_write, MPI_COMM_WORLD);
            }
            else if (pid == 0) {                                                // Output via Process 0
                MPI_Recv(Hnu_c[0], nx * nz, MPI_FLOAT, i_write, i_write, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                MPI_Recv(Hnu_g[0], nx * nz, MPI_FLOAT, i_write, i_write, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                sf_floatwrite(Hnu_c[0], nx * nz, F_c);
                sf_floatwrite(Hnu_g[0], nx * nz, F_g);
            }
            MPI_Barrier(MPI_COMM_WORLD);
        }
    }
}