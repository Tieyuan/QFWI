/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_seis.c: Write synthetic seismograms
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

void write_seis(int i_batch)
/*< Write synthetic seismograms >*/
{
    extern int n_batch, pid, n_proc, nt, n_src, n_rec;
    extern float **syn;
    extern sf_file F_seis;
    int i_write, n_write;

    // Number of processes to output seismograms (n_write)
    if (i_batch < n_batch - 1)  n_write = n_proc;
    else                        n_write = n_src - (n_batch - 1) * n_proc;       // Handle the last batch

    for (i_write = 0; i_write < n_write; i_write++) {
        if (i_write == 0) {                                                     // Process 0 direct output
            if (pid == 0)   sf_floatwrite(syn[0], nt * n_rec, F_seis);
            MPI_Barrier(MPI_COMM_WORLD);
        }
        else {
            if (pid == i_write) {                                               // Send data to Process 0
                MPI_Send(syn[0], nt * n_rec, MPI_FLOAT, 0, i_write, MPI_COMM_WORLD);
            }
            else if (pid == 0) {                                                // Output via Process 0
                MPI_Recv(syn[0], nt * n_rec, MPI_FLOAT, i_write, i_write, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                sf_floatwrite(syn[0], nt * n_rec, F_seis);
            }
            MPI_Barrier(MPI_COMM_WORLD);
        }
    }
}