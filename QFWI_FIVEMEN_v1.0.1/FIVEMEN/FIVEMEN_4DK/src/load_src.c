/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_src.c: Load the source locations and the source time functions
 *              Kaiser-windowed sinc function kernels for arbitrary source positioning (Hicks, 2002)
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

void load_src()
/*< Load the source locations and the source time functions >*/
{
    extern int n_src, n_pml, nt_stf, nt;
    extern int *ix_src, *iz_src;
    extern float *ixo_src, *izo_src;
    extern float ox0, oz0, dx, dz;
    extern int *ietrc_src, *ietrc;
    extern float **stf, **estf_src, **estf, **ostf, *asstf, *nstfcoeff;
    extern float **skwsx, **skwsz;
    extern sf_file F_src, F_stf;

    int i_src;
    sf_axis asrc, at_stf;
    pt2d *src;

    float sxo, szo, sxb, szb, sxi, szi;
    int isxi, iszi;
    int R;
    float b;
    int ix, iz;

    R = 4;
    b = 6.31;

    // Extract the number of sources and allocate memory for variables
    asrc = sf_iaxa(F_src, 2);
    n_src = sf_n(asrc);
    src = pt2dalloc1(n_src);
    ix_src = sf_intalloc(n_src);
    iz_src = sf_intalloc(n_src);
    ixo_src = sf_floatalloc(n_src);
    izo_src = sf_floatalloc(n_src);
    skwsx = sf_floatalloc2(2 * R, n_src);
    skwsz = sf_floatalloc2(2 * R, n_src);

    // Read the source locations
    pt2dread1(F_src, src, n_src, 2);

    // Compute the source gridpoints
    for (i_src = 0; i_src < n_src; i_src++) {
	ixo_src[i_src] = (src[i_src].x - ox0) / dx + n_pml;
	izo_src[i_src] = (src[i_src].z - oz0) / dz + n_pml;
        ix_src[i_src] = (int)((src[i_src].x - ox0) / dx + 0.5) + n_pml;
        iz_src[i_src] = (int)((src[i_src].z - oz0) / dz + 0.5) + n_pml;
    }

    // Read the source time function
    at_stf = sf_iaxa(F_stf, 1);
    nt_stf = sf_n(at_stf);
    stf = sf_floatalloc2(nt_stf, n_src);
    ostf = sf_floatalloc2(nt_stf, n_src);
    asstf = sf_floatalloc(nt_stf);
    nstfcoeff = sf_floatalloc(n_src);
    estf_src = sf_floatalloc2(nt, n_src);
    ietrc_src = sf_intalloc(n_src);
    estf = sf_floatalloc2(nt, n_src);
    ietrc = sf_intalloc(n_src);
    sf_floatread(stf[0], n_src * nt_stf, F_stf);

    for (i_src = 0; i_src < n_src; i_src++) {
        for (ix = 0; ix < 2 * R; ix++) {
	    skwsx[i_src][ix] = 0.;
	}
        for (iz = 0; iz < 2 * R; iz++) {
	    skwsz[i_src][iz] = 0.;
        }
        sxo = ixo_src[i_src];
        szo = izo_src[i_src];
        sxb = (float)((int)(ixo_src[i_src]) - R + 1);
        szb = (float)((int)(izo_src[i_src]) - R + 1);
        for (iz = 0; iz < 2 * R; iz++) {
            szi = szb + (float)(iz);
            iszi = ((int)(izo_src[i_src]) - R + 1) + iz;
	    if ((float)(szi - szo) > 0.001f || (float)(szi-szo) < -0.001f) {
               skwsz[i_src][iz] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(szi - szo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b)) * sin((float)(szi - szo) * SF_PI) / (SF_PI * (float)(szi - szo));
	    }
	    if ((float)(szi - szo) <= 0.001f && (float)(szi - szo) >= -0.001f) {
               skwsz[i_src][iz] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(szi - szo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b));
	    }
        }
        for (ix = 0; ix < 2 * R; ix++) {
            sxi = sxb + (float)(ix);
            isxi = ((int)(ixo_src[i_src]) - R + 1) + ix;
	    if ((float)(sxi - sxo) > 0.001f || (float)(sxi-sxo) < -0.001f) {
               skwsx[i_src][ix] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(sxi - sxo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b)) * sin((float)(sxi - sxo) * SF_PI) / (SF_PI * (float)(sxi - sxo));
            }
	    if ((float)(sxi - sxo) <= 0.001f && (float)(sxi - sxo) >= -0.001f) {
               skwsx[i_src][ix] += (float)gsl_sf_bessel_In(0, (double)(b * sqrt(1 - pow(((float)(sxi - sxo) / (float)(R)), 2)))) / (float)gsl_sf_bessel_In(0, (double)(b));
            }
	}
    }
    // Free variables
    free(src);
}
