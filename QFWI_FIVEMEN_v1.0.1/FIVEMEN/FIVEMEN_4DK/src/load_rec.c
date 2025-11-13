/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_rec.c: Load receiver location information
 *              Adjustment for vertical velocity and vertical strain measurements
 *              Kaiser-windowed sinc function kernels for arbitrary receiver positioning (Hicks, 2002)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 10/30/2025
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>
#include <math.h>
#include <gsl/gsl_sf_bessel.h>

void load_rec()
/*< Load receiver location information >*/
{
    extern int n_src, n_rec, n_pml, geot;
    extern int *ix_rec, *iz_rec;
    extern float *ixo_rec, *izo_rec;
    extern int **ix_rec_all, **iz_rec_all;
    extern float **ixo_rec_all, **izo_rec_all;
    extern float ***rkwsx, ***rkwsz;
    extern float ox0, oz0, dx, dz;
    extern sf_file F_rec;

    int i_src, i_rec;
    float ***rec;
    sf_axis arec, asrc;

    float rxo, rzo, rxb, rzb, rxi, rzi;
    int irxi, irzi;
    int R;
    float b;
    int ix, iz;

    R = 4;
    b = 6.31;

    // Extract the number of receivers for each source and allocate memory
    arec = sf_iaxa(F_rec, 2);
    asrc = sf_iaxa(F_rec, 3);
    n_rec = sf_n(arec);
    n_src = sf_n(asrc);

    rec        = sf_floatalloc3(2, n_rec, n_src);
    ix_rec_all = sf_intalloc2(n_rec, n_src);
    iz_rec_all = sf_intalloc2(n_rec, n_src);
    ixo_rec_all = sf_floatalloc2(n_rec, n_src);
    izo_rec_all = sf_floatalloc2(n_rec, n_src);
    ix_rec     = sf_intalloc(n_rec);
    iz_rec     = sf_intalloc(n_rec);
    ixo_rec     = sf_floatalloc(n_rec);
    izo_rec     = sf_floatalloc(n_rec);
    rkwsx        = sf_floatalloc3(2 * R, n_rec, n_src);
    rkwsz        = sf_floatalloc3(2 * R, n_rec, n_src);

    // Load receiver locations
    sf_floatread(rec[0][0], 2 * n_rec * n_src, F_rec);

    // Compute the receiver gridpoints
    switch (geot) {
	    case 1:
                for (i_src = 0; i_src < n_src; i_src++) {
                    for (i_rec = 0; i_rec < n_rec; i_rec++) {
                        ixo_rec_all[i_src][i_rec] = (rec[i_src][i_rec][0] - ox0) / dx + n_pml;
                        izo_rec_all[i_src][i_rec] = (rec[i_src][i_rec][1] - oz0) / dz + n_pml;
                        ix_rec_all[i_src][i_rec] = (int)((rec[i_src][i_rec][0] - ox0) / dx + 0.5) + n_pml;
                        iz_rec_all[i_src][i_rec] = (int)((rec[i_src][i_rec][1] - oz0) / dz + 0.5) + n_pml;
                    }
                }
		break;
	    case 2:
                for (i_src = 0; i_src < n_src; i_src++) {
                    for (i_rec = 0; i_rec < n_rec; i_rec++) {
                        ixo_rec_all[i_src][i_rec] = (rec[i_src][i_rec][0] - ox0) / dx + n_pml;
                        izo_rec_all[i_src][i_rec] = (rec[i_src][i_rec][1] - oz0) / dz - 0.5 + n_pml;
                        ix_rec_all[i_src][i_rec] = (int)((rec[i_src][i_rec][0] - ox0) / dx + 0.5) + n_pml;
                        iz_rec_all[i_src][i_rec] = (int)((rec[i_src][i_rec][1] - oz0) / dz + 0.5) + n_pml;
                    }
                }
		break;
	    case 3:
                for (i_src = 0; i_src < n_src; i_src++) {
                    for (i_rec = 0; i_rec < n_rec; i_rec++) {
                        ixo_rec_all[i_src][i_rec] = (rec[i_src][i_rec][0] - ox0) / dx + n_pml;
                        izo_rec_all[i_src][i_rec] = (rec[i_src][i_rec][1] - oz0) / dz + n_pml;
                        ix_rec_all[i_src][i_rec] = (int)((rec[i_src][i_rec][0] - ox0) / dx + 0.5) + n_pml;
                        iz_rec_all[i_src][i_rec] = (int)((rec[i_src][i_rec][1] - oz0) / dz + 0.5) + n_pml;
                    }
                }
		break;
    }

    for (i_src = 0; i_src < n_src; i_src++) {
        for (i_rec = 0; i_rec < n_rec; i_rec++) {
            for (ix = 0; ix < 2 * R; ix++) {
	        rkwsx[i_src][i_rec][ix] = 0.;
	    }
            for (iz = 0; iz < 2 * R; iz++) {
	        rkwsz[i_src][i_rec][iz] = 0.;
            }
            rxo = ixo_rec_all[i_src][i_rec];
            rzo = izo_rec_all[i_src][i_rec];
            rxb = (float)((int)(ixo_rec_all[i_src][i_rec]) - R + 1);
            rzb = (float)((int)(izo_rec_all[i_src][i_rec]) - R + 1);
            for (iz = 0; iz < 2 * R; iz++) {
                rzi = rzb + (float)(iz);
                irzi = ((int)(izo_rec_all[i_src][i_rec]) - R + 1) + iz;
	        if ((float)(rzi - rzo) > 0.001f || (float)(rzi-rzo) < -0.001f) {
                   rkwsz[i_src][i_rec][iz] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(rzi - rzo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b)) * sin((float)(rzi - rzo) * SF_PI) / (SF_PI * (float)(rzi - rzo));
	        }
	        if ((float)(rzi - rzo) <= 0.001f && (float)(rzi - rzo) >= -0.001f) {
                   rkwsz[i_src][i_rec][iz] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(rzi - rzo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b));
	        }
            }
            for (ix = 0; ix < 2 * R; ix++) {
                rxi = rxb + (float)(ix);
                irxi = ((int)(ixo_rec_all[i_src][i_rec]) - R + 1) + ix;
	        if ((float)(rxi - rxo) > 0.001f || (float)(rxi-rxo) < -0.001f) {
                   rkwsx[i_src][i_rec][ix] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(rxi - rxo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b)) * sin((float)(rxi - rxo) * SF_PI) / (SF_PI * (float)(rxi - rxo));
		}
	        if ((float)(rxi - rxo) <= 0.001f && (float)(rxi - rxo) >= -0.001f) {
                   rkwsx[i_src][i_rec][ix] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(rxi - rxo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b));
		}
            }
	}
    }

    // Free variables
    free(rec);
}
