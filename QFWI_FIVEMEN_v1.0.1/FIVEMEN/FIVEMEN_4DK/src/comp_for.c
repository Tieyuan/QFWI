/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  comp_for.c: Forward simulation
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <math.h>
#include <mpi.h>
#include <fd.h>

void comp_for()
/*< Forward simulation >*/
{
    extern bool verb, snap, prog;
    extern int nt, n_src, n_proc, n_batch, pid, it, i_src, nsdt, n_rec;
    extern float **p, ***s_p, **syn, **uz_sgz;
    int i_batch;
    
    n_batch = (ceil)((float)n_src / (float)n_proc);     // Number of batches
    if (pid == 0 && verb)   print_info_for();    

    // Simulate batch by batch
    for (i_batch = 0; i_batch < n_batch; i_batch++)
    {
        if (pid == 0 && verb)                   print_batch_info(i_batch);
        i_src = n_proc * i_batch + pid;         // Source index
        if (i_src < n_src) {                    // Handle the leftover processes of the last batch
            get_rec_loc();                      // Get the receiver locations for the current source
            init_wfvar();                       // Initialize wavefield state variables
            memset(syn[0], 0, n_rec * nt * sizeof(float));
            /*-------------------------------- TIME LOOP BEGIN ------------------------------------*/
            for (it = 0; it < nt; it++){
                update_wfvar();                         // Update wavefield state variables
                add_for_src();                          // Add additive point source
                if (pid == 0 && verb && prog)   print_progress(it, nt);
                ext_seis();                             // Extract synthetic seismograms at the receivers
                if(snap && (it % nsdt == 0)){
                    ext_snap_for(it / nsdt, p, s_p);    // Extract wavefield snapshots (pressure)
                }
            }
            /*--------------------------------  TIME LOOP END  ------------------------------------*/
        }
        MPI_Barrier(MPI_COMM_WORLD);
        write_seis(i_batch);                    // Write synthetic seismograms
        if(snap)    write_snap(i_batch);        // Write wavefield snapshots (pressure)
    }

}
