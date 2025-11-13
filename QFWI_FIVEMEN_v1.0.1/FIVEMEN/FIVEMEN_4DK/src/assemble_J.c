/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  assemble_J.c: Assemble objective function (or any scalar) from different processes
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/10/2020
--------------------------------------------------------------------------------*/
#include <mpi.h>

void assemble_J(float *J_src, float *J_bat, float *J)
/*< Assemble objective function (or any scalar) from different processes >*/
{
    /*----------------------------------------------------------------------------
     *  Input 
     *      J_src: objective function of each source
     *  Output
     *      J_bat: objective function of each batch (on Process 0)
     *      J:     assembled objective function (on Process 0)
    ----------------------------------------------------------------------------*/

    extern int pid;

    // Objective function reduction
    MPI_Reduce(J_src, J_bat, 1, MPI_FLOAT, MPI_SUM, 0, MPI_COMM_WORLD);
    
    // Update the assembled objective function
    if (pid == 0)   *J += *J_bat;
}