/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_a.c: Generate the adjoint source
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <math.h>
#include <stdio.h>
#include <fd.h>
#include <mpi.h>

void gen_src_a()
/*< Generate the adjoint source >*/
{
    extern int nt, n_rec, obj, i_src, r_int, n_pml, i_giter;
    extern int n_src, nt_stf;
    extern int *ix_rec, *iz_rec;
    extern float dt, J_src;
    extern float *d_tr, *s_tr, *a_tr;
    extern float **c, **src_a, **src_a_p, **syn, **rho;
    extern float ***dat;
    extern float **stf, *asstf;
    extern float *nstfcoeff;

    int i_rec, it;
    float J_sr;
    float nd, ns;
    float ncsgstf, nasstf;
/*
    if (i_giter == 0) {
       ncsgstf = 0.f;
       nasstf = 0.f;
       for (it = 0; it < nt_stf; it++) {
           ncsgstf += pow(stf[i_src][it], 2) * dt;
           nasstf += pow(asstf[it], 2) * dt;
       }
       ncsgstf = sqrt(ncsgstf);
       nasstf = sqrt(nasstf);
       nstfcoeff[i_src] = 0.f;
       for (it = 0; it < nt_stf; it++) {
           if (ncsgstf > 1.e-10f && nasstf > 1.e-10f) {
              nstfcoeff[i_src] += (stf[i_src][it]/ncsgstf)*(asstf[it]/nasstf) * dt;
	   }
       }
       fprintf(stderr, "\nSTF COEFFICIENT: %d, %10.3f\n", i_src, nstfcoeff[i_src]);
       if (nstfcoeff[i_src] <= 0.f) {
          nstfcoeff[i_src] = 0.f;
       }
    }
*/
    nstfcoeff[i_src] = 1.;
    // Compute the objective function for the current source and generate the adjoint source
    switch (obj) {
        case 1:     // Waveform
            for (i_rec = 0; i_rec < n_rec; i_rec++) {               // Loop over all the traces
                if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                    for (it = 0; it < nt; it++) {
                        src_a[it][i_rec] = 0.f;
                    }
                    continue;
                }
                ext_trace(i_rec, nt, dat[i_src], d_tr);             // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                    // Extract synthetic trace
                nd = 0.f;
                ns = 0.f;
                for (it = 0; it < nt; it++) {
                    nd += pow(d_tr[it], 2) * dt;
                    ns += pow(s_tr[it], 2) * dt;
                }
                nd = sqrt(nd);
                ns = sqrt(ns);
		if (nd < 1.e-30f || ns < 1.e-30f) {
                   for (it = 0; it < nt; it++) {
		       d_tr[it] = 0.f;	   
		       s_tr[it] = 0.f;
//                     dat[i_src][it][i_rec] = d_tr[it];
//		       syn[it][i_rec] = s_tr[it];
		   }
		}
                J_waveform(nt, dt, s_tr, d_tr, &J_sr);              // Objective function of this trace (source/receiver)
                J_src += J_sr * nstfcoeff[i_src];                                      // Objective function of this source
                asrc_waveform(nt, s_tr, d_tr, a_tr);                // Adjoint source of this trace
                for (it = 0; it < nt; it++) {                       // Assemble adjoint sources from different receivers
                    src_a[it][i_rec] = a_tr[it] * nstfcoeff[i_src];
                }
            }
            break;
        
        case 2:     // Traveltime
            for (i_rec = 0; i_rec < n_rec; i_rec++) {               // Loop over all the traces
                if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                    for (it = 0; it < nt; it++) {
                        src_a[it][i_rec] = 0.f;
                    }
                    continue;
                }
                ext_trace(i_rec, nt, dat[i_src], d_tr);             // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                    // Extract synthetic trace
                nd = 0.f;
                ns = 0.f;
                for (it = 0; it < nt; it++) {
                    nd += pow(d_tr[it], 2) * dt;
                    ns += pow(s_tr[it], 2) * dt;
                }
                nd = sqrt(nd);
                ns = sqrt(ns);
		if (nd < 1.e-30f || ns < 1.e-30f) {
                   for (it = 0; it < nt; it++) {
		       d_tr[it] = 0.f;	   
		       s_tr[it] = 0.f;
//                       dat[i_src][it][i_rec] = d_tr[it];
//		       syn[it][i_rec] = s_tr[it];
		   }
		}
                J_traveltime(nt, r_int, dt, s_tr, d_tr, &J_sr);     // Objective function of this trace (source/receiver)
                J_src += J_sr;                                      // Objective function of this source
                asrc_traveltime(nt, r_int, dt, s_tr, d_tr, a_tr);   // Adjoint source of this trace
                for (it = 0; it < nt; it++) {                       // Assemble adjoint sources from different receivers
                    src_a[it][i_rec] = a_tr[it];
                }
            }
            break;
        
        case 3:     // Amplitude
            for (i_rec = 0; i_rec < n_rec; i_rec++) {               // Loop over all the traces
                if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                    for (it = 0; it < nt; it++) {
                        src_a[it][i_rec] = 0.f;
                    }
                    continue;
                }
                ext_trace(i_rec, nt, dat[i_src], d_tr);             // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                    // Extract synthetic trace
                nd = 0.f;
                ns = 0.f;
                for (it = 0; it < nt; it++) {
                    nd += pow(d_tr[it], 2) * dt;
                    ns += pow(s_tr[it], 2) * dt;
                }
                nd = sqrt(nd);
                ns = sqrt(ns);
		if (nd < 1.e-30f || ns < 1.e-30f) {
                   for (it = 0; it < nt; it++) {
		       d_tr[it] = 0.f;	   
		       s_tr[it] = 0.f;
//                       dat[i_src][it][i_rec] = d_tr[it];
//		       syn[it][i_rec] = s_tr[it];
		   }
		}
                J_amplitude(nt, dt, s_tr, d_tr, &J_sr);             // Objective function of this trace (source/receiver)
                J_src += J_sr;                                      // Objective function of this source
                asrc_amplitude(nt, dt, s_tr, d_tr, a_tr);           // Adjoint source of this trace
                for (it = 0; it < nt; it++) {                       // Assemble adjoint sources from different receivers
                    src_a[it][i_rec] = a_tr[it];
                }
            }
            break;

        case 4:     // Envelope
            for (i_rec = 0; i_rec < n_rec; i_rec++) {               // Loop over all the traces
                if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                    for (it = 0; it < nt; it++) {
                        src_a[it][i_rec] = 0.f;
                    }
                    continue;
                }
                ext_trace(i_rec, nt, dat[i_src], d_tr);             // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                    // Extract synthetic trace
                nd = 0.f;
                ns = 0.f;
                for (it = 0; it < nt; it++) {
                    nd += pow(d_tr[it], 2) * dt;
                    ns += pow(s_tr[it], 2) * dt;
                }
                nd = sqrt(nd);
                ns = sqrt(ns);
		if (nd < 1.e-30f || ns < 1.e-30f) {
                   for (it = 0; it < nt; it++) {
		       d_tr[it] = 0.f;	   
		       s_tr[it] = 0.f;
//                       dat[i_src][it][i_rec] = d_tr[it];
//		       syn[it][i_rec] = s_tr[it];
		   }
		}
                J_envelope(nt, dt, s_tr, d_tr, &J_sr);              // Objective function of this trace (source/receiver)                
                J_src += J_sr;                                      // Objective function of this source
                asrc_envelope(nt, dt, s_tr, d_tr, a_tr);            // Adjoint source of this trace
                for (it = 0; it < nt; it++) {                       // Assemble adjoint sources from different receivers
                    src_a[it][i_rec] = a_tr[it];
                }
            }
            break;
        
        case 5:     // Reverse-time migration (RTM): back-propagate the data (masked)
            for (i_rec = 0; i_rec < n_rec; i_rec++) {               // Loop over all the traces
                if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                    for (it = 0; it < nt; it++) {
                        src_a[it][i_rec] = 0.f;
                    }
                    continue;
                }
                ext_trace(i_rec, nt, dat[i_src], d_tr);             // Extract data trace
                nd = 0.f;
                for (it = 0; it < nt; it++) {
                    nd += pow(d_tr[it], 2) * dt;
                }
                nd = sqrt(nd);
		if (nd < 1.e-30f) {
                   for (it = 0; it < nt; it++) {
		       d_tr[it] = 0.f;	   
//                       dat[i_src][it][i_rec] = d_tr[it];
		   }
		}
                asrc_rtm(nt, d_tr, a_tr);                           // Adjoint source of this trace
                for (it = 0; it < nt; it++) {                       // Assemble adjoint sources from different receivers
                    src_a[it][i_rec] = a_tr[it];
                }
            }
            break;

        case 6:     // Normalized L2 (Global correlation)
            for (i_rec = 0; i_rec < n_rec; i_rec++) {               // Loop over all the traces
                if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                    for (it = 0; it < nt; it++) {
                        src_a[it][i_rec] = 0.f;
                    }
                    continue;
                }
                ext_trace(i_rec, nt, dat[i_src], d_tr);             // Extract data trace
                ext_trace(i_rec, nt, syn, s_tr);                    // Extract synthetic trace
                nd = 0.f;
                ns = 0.f;
                for (it = 0; it < nt; it++) {
                    nd += pow(d_tr[it], 2) * dt;
                    ns += pow(s_tr[it], 2) * dt;
                }
                nd = sqrt(nd);
                ns = sqrt(ns);
		if (nd < 1.e-30f || ns < 1.e-30f) {
                   for (it = 0; it < nt; it++) {
		       d_tr[it] = 0.f;	   
		       s_tr[it] = 0.f;
//                     dat[i_src][it][i_rec] = d_tr[it];
//		       syn[it][i_rec] = s_tr[it];
		   }
		}
                J_normalized(nt, dt, s_tr, d_tr, &J_sr);            // Objective function of this trace (source/receiver)
                J_src += J_sr * nstfcoeff[i_src];                                      // Objective function of this source
                asrc_normalized(nt, dt, s_tr, d_tr, a_tr);                // Adjoint source of this trace
                for (it = 0; it < nt; it++) {                       // Assemble adjoint sources from different receivers
                    src_a[it][i_rec] = a_tr[it] * nstfcoeff[i_src];
                }
		if (nd < 1.e-30f || ns < 1.e-30f) {
                   for (it = 0; it < nt; it++) {
		       a_tr[it] = 0.f;	   
//		       src_a[it][i_rec] = a_tr[it];
		   }
		}
            }
            break;
    }
    
    // Convert to pressure source
    conv2psrc_sc(nt, n_rec, n_pml, ix_rec, iz_rec, dt, c, rho, src_a, src_a_p);
}
