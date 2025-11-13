/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  add_adj_src.c: Add adjoint source (pressure, vertical velocity, and vertical strain sources)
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

void add_adj_src()
/*< Add adjoint source (pressure source) >*/
{
    extern int n_rec, it, i_src, geot;
    extern int *ix_rec, *iz_rec;
    extern float *ixo_rec, *izo_rec;
    extern float ***rkwsx, ***rkwsz;
    extern float dx, dz;
    extern float **p, **src_a_p;
    extern float **rho, **c;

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
                           p[irxi][irzi] += src_a_p[it][i_rec] / dx / dz * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] * rho[irxi][irzi] * pow(c[irxi][irzi], 2);
	               }	
                   }	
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
                           p[irxi][irzi] += src_a_p[it][i_rec] / dx / dz * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / (dz) * rho[irxi][irzi] * pow(c[irxi][irzi], 2);
                           p[irxi][irzi + 1] += -src_a_p[it][i_rec] / dx / dz * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / (dz) * rho[irxi][irzi + 1] * pow(c[irxi][irzi + 1], 2);
	               }	
                   }	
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
                           p[irxi][irzi - 1] += -src_a_p[it][i_rec] / dx / dz * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz * rho[irxi][irzi - 1] * pow(c[irxi][irzi - 1], 2);
                           p[irxi][irzi] += 2 * src_a_p[it][i_rec] / dx / dz * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz * rho[irxi][irzi] * pow(c[irxi][irzi], 2);
                           p[irxi][irzi + 1] += -src_a_p[it][i_rec] / dx / dz * rkwsx[i_src][i_rec][ix] * rkwsz[i_src][i_rec][iz] / dz / dz * rho[irxi][irzi + 1] * pow(c[irxi][irzi + 1], 2);
	               }	
                   }	
                }
            }
	    break;
    }
}
