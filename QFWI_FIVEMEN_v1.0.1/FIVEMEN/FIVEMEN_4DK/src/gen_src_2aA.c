/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_2aA.c: Generate part A of the 2nd-order adjoint source (pressure, vertical velocity, vertical strain)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/

#include <stdio.h>
#include <rsf.h>
#include <fd.h>

void gen_src_2aA()
/*< Generate part A of the 2nd-order adjoint source >*/
{
    /*----------------------------------------------------------------------------
     *  L* mu1 = < mu2, d^2J/dp^2 >_U
    ----------------------------------------------------------------------------*/

    extern bool usedmask;
    extern int nt, n_rec, obj, i_src, geot;
    extern int *ix_rec, *iz_rec;
    extern float *ixo_rec, *izo_rec;
    extern float ***rkwsx, ***rkwsz;
    extern float **synmu2;
    extern float ***src_2a, ***s_mu2, ***dmask, **rho;
    extern float dx, dz;

    int it, i_rec;
    float dm;
    int irxi, irzi;
    int ix, iz;
    int R;

    R = 4;

    switch (geot)
    {    
	   case 1: 
           switch (obj)
           {
                  case 1:     // Waveform
                  // L* mu1 = R* R mu2
                  for (i_rec = 0; i_rec < n_rec; i_rec++) {

                      if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                         continue;
                      }

                      for (it = 0; it < nt - 1; it++) {
                          // Apply data mask
                          if (usedmask) {
                             dm = dmask[i_src][nt - 1 - it][i_rec];
                          } else {
                             dm = 1.;
                          }
                          for (iz = 0; iz < 2 * R; iz++) {
	                      for (ix = 0; ix < 2 * R; ix++) {
                                  irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                                  irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                                  synmu2[it][i_rec] += s_mu2[nt - 1 - it][irxi][irzi] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] * dm;
	                      }	
                          }	
                          for (iz = 0; iz < 2 * R; iz++) {
	                      for (ix = 0; ix < 2 * R; ix++) {
                                  irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                                  irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                                  src_2a[it][irxi][irzi] += synmu2[it][i_rec] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz];
	                      }	
                          }	
                      }
                  }
                  break;

                  case 2:     // Traveltime
                  fprintf(stderr, "TODO\n");
                  exit(0);
            
                  case 3:     // Amplitude
                  fprintf(stderr, "TODO\n");
                  exit(0);
           }
	   break;

	   case 2: 
           switch (obj)
           {
                  case 1:     // Waveform
                  // L* mu1 = R* R mu2
                  for (i_rec = 0; i_rec < n_rec; i_rec++) {

                      if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                         continue;
                      }

                      for (it = 0; it < nt - 1; it++) {
                          // Apply data mask
                          if (usedmask) {
                             dm = dmask[i_src][nt - 1 - it][i_rec];
                          } else {
                             dm = 1.;
                          }
                          for (iz = 0; iz < 2 * R; iz++) {
	                      for (ix = 0; ix < 2 * R; ix++) {
                                  irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                                  irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                                  synmu2[it][i_rec] += s_mu2[nt - 1 - it][irxi][irzi] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] * dm / (dz);
                                  synmu2[it][i_rec] += -s_mu2[nt - 1 - it][irxi][irzi + 1] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] * dm / (dz);
	                      }	
                          }	
                          for (iz = 0; iz < 2 * R; iz++) {
	                      for (ix = 0; ix < 2 * R; ix++) {
                                  irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                                  irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                                  src_2a[it][irxi][irzi] += synmu2[it][i_rec] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / (dz);
                                  src_2a[it][irxi][irzi + 1] += -synmu2[it][i_rec] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / (dz);
	                      }	
                          }	
                      }
                  }
                  break;

                  case 2:     // Traveltime
                  fprintf(stderr, "TODO\n");
                  exit(0);
            
                  case 3:     // Amplitude
                  fprintf(stderr, "TODO\n");
                  exit(0);
           }
	   break;

	   case 3: 
           switch (obj)
           {
                  case 1:     // Waveform
                  // L* mu1 = R* R mu2
                  for (i_rec = 0; i_rec < n_rec; i_rec++) {

                      if (!inside_model_rec(i_rec)) {                     // Deal with the receivers outside the model domain
                         continue;
                      }

                      for (it = 0; it < nt - 1; it++) {
                          // Apply data mask
                          if (usedmask) {
                             dm = dmask[i_src][nt - 1 - it][i_rec];
                          } else {
                             dm = 1.;
                          }
                          for (iz = 0; iz < 2 * R; iz++) {
	                      for (ix = 0; ix < 2 * R; ix++) {
                                  irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                                  irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                                  synmu2[it][i_rec] += -s_mu2[nt - 1 - it][irxi][irzi - 1] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] * dm / dz / dz;
                                  synmu2[it][i_rec] += 2 * s_mu2[nt - 1 - it][irxi][irzi] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] * dm / dz / dz;
                                  synmu2[it][i_rec] += -s_mu2[nt - 1 - it][irxi][irzi + 1] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] * dm / dz / dz;
	                      }	
                          }	
                          for (iz = 0; iz < 2 * R; iz++) {
	                      for (ix = 0; ix < 2 * R; ix++) {
                                  irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                                  irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                                  src_2a[it][irxi][irzi - 1] += -synmu2[it][i_rec] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz;
                                  src_2a[it][irxi][irzi] += 2 * synmu2[it][i_rec] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz;
                                  src_2a[it][irxi][irzi + 1] += -synmu2[it][i_rec] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz;
	                      }	
                          }	
                      }
                  }
                  break;

                  case 2:     // Traveltime
                  fprintf(stderr, "TODO\n");
                  exit(0);
            
                  case 3:     // Amplitude
                  fprintf(stderr, "TODO\n");
                  exit(0);
           }
	   break;
    }
}
