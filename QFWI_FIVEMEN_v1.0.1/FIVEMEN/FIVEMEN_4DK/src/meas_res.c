/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  meas_res.c: Measure the residual between data and synthetic (single source)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/12/2020
--------------------------------------------------------------------------------*/

// #include <math.h>
#include <fd.h>

void meas_res(int n_rec, int nt, int obj, float dt, float **dat, float **syn, float *J)
/*< Measure the residual between data and synthetic (single source) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      n_rec: number of receivers
     *      nt:    number of time steps
     *      obj:   objective function index
     *             (1-waveform; 2-traveltime; 3-amplitude; 4-envelope)
     *      dt:    time interval
     *      dat:   observed seismogram (shot gather)
     *      syn:   synthetic seismogram (shot gather)
     *  Output
     *      J:     objective function
    ----------------------------------------------------------------------------*/

    extern int r_int;
    int i_rec;
    float Jr;
    float *d_tr, *s_tr;

    // Memory allocation for the data and synthetic traces
    d_tr = sf_floatalloc(nt);
    s_tr = sf_floatalloc(nt);

    *J = 0;     // Zero initialization

    switch (obj) {
        case 1:     // Waveform
            for (i_rec = 0; i_rec < n_rec; i_rec ++) {          // Loop over all the traces
                ext_trace(i_rec, nt, dat, d_tr);                // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                // Extract synthetic trace
                J_waveform(nt, dt, s_tr, d_tr, &Jr);            // Objective function of this trace
                *J += Jr;                                       // Update the overall objective function
            }
            break;

        case 2:     // Traveltime
            for (i_rec = 0; i_rec < n_rec; i_rec ++) {          // Loop over all the traces
                ext_trace(i_rec, nt, dat, d_tr);                // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                // Extract synthetic trace
                J_traveltime(nt, r_int, dt, s_tr, d_tr, &Jr);   // Objective function of this trace
                *J += Jr;                                       // Update the overall objective function
            }
            break;

        case 3:     // Amplitude
            for (i_rec = 0; i_rec < n_rec; i_rec ++) {          // Loop over all the traces
                ext_trace(i_rec, nt, dat, d_tr);                // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                // Extract synthetic trace
                J_amplitude(nt, dt, s_tr, d_tr, &Jr);           // Objective function of this trace
                *J += Jr;                                       // Update the overall objective function
            }
            break;
        
        case 4:     // Envelope
            for (i_rec = 0; i_rec < n_rec; i_rec ++) {          // Loop over all the traces
                ext_trace(i_rec, nt, dat, d_tr);                // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                // Extract synthetic trace
                J_envelope(nt, dt, s_tr, d_tr, &Jr);            // Objective function of this trace
                *J += Jr;                                       // Update the overall objective function
            }
            break;
    }

    // Free variables
    free(d_tr); free(s_tr);
}
