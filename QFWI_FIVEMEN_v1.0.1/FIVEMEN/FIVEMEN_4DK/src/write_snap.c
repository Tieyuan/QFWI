/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_snap.c: Write wavefield snapshots
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/06/2020
--------------------------------------------------------------------------------*/
#include <mpi.h>
#include <rsf.h>

void write_snap(int i_batch)
/*< Write wavefield snapshots >*/
{
    extern int n_batch, pid, n_proc, nt_snap, nx, nz, n_src;
    extern float ***s_p;
    extern sf_file F_snap;
    int i_write, n_write;

    // Number of processes to output snapshots (n_write)
    if (i_batch < n_batch - 1)  n_write = n_proc;
    else                        n_write = n_src - (n_batch - 1) * n_proc;       // Handle the last batch

    for (i_write = 0; i_write < n_write; i_write++) {
        if (i_write == 0) {                                                     // Process 0 direct output
            if (pid == 0)   sf_floatwrite(s_p[0][0], nz * nx * nt_snap, F_snap);
            MPI_Barrier(MPI_COMM_WORLD);
        }
        else {
            if (pid == i_write) {                                               // Send data to Process 0
                MPI_Send(s_p[0][0], nz * nx * nt_snap, MPI_FLOAT, 0, i_write, MPI_COMM_WORLD);
            }
            else if (pid == 0) {                                                // Output via Process 0
                MPI_Recv(s_p[0][0], nz * nx * nt_snap, MPI_FLOAT, i_write, i_write, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                sf_floatwrite(s_p[0][0], nz * nx * nt_snap, F_snap);
            }
            MPI_Barrier(MPI_COMM_WORLD);
        }
    }
}
