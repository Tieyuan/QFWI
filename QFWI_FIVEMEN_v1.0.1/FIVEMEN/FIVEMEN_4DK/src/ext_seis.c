/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_seis.c: Extract synthetic seismograms at the receivers (pressure, vertical velocity, vertical strain)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/
#include <fd.h>
#include <math.h>
#include <rsf.h>
#include <gsl/gsl_sf_bessel.h>

void ext_seis()
/*< Extract synthetic seismograms at the receivers >*/
{
    extern int n_rec, it, i_src, geot;
    extern int *ix_rec, *iz_rec;
    extern float *ixo_rec, *izo_rec;
    extern float ***rkwsx, ***rkwsz;
    extern float **syn, **p, **uz_sgz;
    extern float **rho;
    extern float dx, dz;
    int i_rec;

    int irxi, irzi;
    int ix, iz;
    int R;

    R = 4;

    switch (geot) {
        case 1:	    
            for (i_rec = 0; i_rec < n_rec; i_rec++) {
                if (inside_model(ix_rec[i_rec], iz_rec[i_rec])) {
                   for (iz = 0; iz < 2 * R; iz++) {
	               for (ix = 0; ix < 2 * R; ix++) {
                           irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                           irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                           syn[it][i_rec] += p[irxi][irzi] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz];
	               }	
                   }
//                           syn[it][i_rec] = p[ix_rec[i_rec]][iz_rec[i_rec]];
                } else {
                       syn[it][i_rec] = 0;
                }
            }
	    break;
        case 2:	    
            for (i_rec = 0; i_rec < n_rec; i_rec++) {
                if (inside_model(ix_rec[i_rec], iz_rec[i_rec])) {
                   for (iz = 0; iz < 2 * R; iz++) {
	               for (ix = 0; ix < 2 * R; ix++) {
                           irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                           irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                           syn[it][i_rec] += p[irxi][irzi] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / (dz);
                           syn[it][i_rec] += -p[irxi][irzi + 1] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / (dz);
	               }	
                   }	
//                           syn[it][i_rec] += p[ix_rec[i_rec]][iz_rec[i_rec]] / (dz);
//                           syn[it][i_rec] += -p[ix_rec[i_rec]][iz_rec[i_rec] + 1] / (dz);
//                           syn[it][i_rec] = uz_sgz[ix_rec[i_rec]][iz_rec[i_rec]];
                } else {
                       syn[it][i_rec] = 0;
                }
            }
	    break;
        case 3:	    
            for (i_rec = 0; i_rec < n_rec; i_rec++) {
                if (inside_model(ix_rec[i_rec], iz_rec[i_rec])) {
                   for (iz = 0; iz < 2 * R; iz++) {
	               for (ix = 0; ix < 2 * R; ix++) {
                           irxi = (int)(ixo_rec[i_rec]) - R + 1 + ix;
                           irzi = (int)(izo_rec[i_rec]) - R + 1 + iz;
                           syn[it][i_rec] += -p[irxi][irzi - 1] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz;
                           syn[it][i_rec] += 2 * p[irxi][irzi] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz;
                           syn[it][i_rec] += -p[irxi][irzi + 1] * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz;
	               }	
                   }	
                } else {
                       syn[it][i_rec] = 0;
                }
            }
	    break;
    }     
}
