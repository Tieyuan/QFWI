/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  write_dis_dat.c: Write distributed data
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/14/2020
--------------------------------------------------------------------------------*/
#include <mpi.h>
#include <rsf.h>

void write_dis_dat(int i_batch, int n_dat, float *dat, sf_file F_out)
/*< Write distributed data >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      i_batch: batch index
     *      n_dat:   size of data
     *      dat:     pointer to the head of the distributed data
     *      F_out:   output file
    ----------------------------------------------------------------------------*/

    extern int n_batch, pid, n_proc, n_src;
    int i_write, n_write;

    // Number of processes to output data (n_write)
    if (i_batch < n_batch - 1)  n_write = n_proc;
    else                        n_write = n_src - (n_batch - 1) * n_proc;       // Handle the last batch

    // Send data to Process 0 and output
    for (i_write = 0; i_write < n_write; i_write++) {
        if (i_write == 0) {                                                     // Process 0 direct output
            if (pid == 0)   sf_floatwrite(dat, n_dat, F_out);
            MPI_Barrier(MPI_COMM_WORLD);
        }
        else {
            if (pid == i_write) {                                               // Send data to Process 0
                MPI_Send(dat, n_dat, MPI_FLOAT, 0, i_write, MPI_COMM_WORLD);
            }
            else if (pid == 0) {                                                // Output via Process 0
                MPI_Recv(dat, n_dat, MPI_FLOAT, i_write, i_write, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                sf_floatwrite(dat, n_dat, F_out);
            }
            MPI_Barrier(MPI_COMM_WORLD);
        }
    }
}