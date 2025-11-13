/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_srt.c: Set up the SRT (source region taper)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void setup_srt()
/*< Set up the SRT (source region taper) >*/
{
    /*----------------------------------------------------------------------------
     *  SRT (source region taper)
     * 
     *  Taper the source regions (both forward and adjoint sources, both 1st and 
     *  2nd order, i.e., original sources and receivers) in order to get rid of 
     *  the cross-shape artifacts in the Frechet kernels and Hessian-vector products.
     *  
     *  The size of the source region is quantified by its radius (r).
     * 
     *  2-D Gaussian taper: taper = 1 - exp(-d^2 / sigma^2)
     *  d: distance to the center of the taper (source/receiver location)
     *  sigma: Gaussian coefficient (sigma - => taper steepness +)
     *  
     *  Both r and sigma are defined relative to the wavelength
    ----------------------------------------------------------------------------*/

    extern int nrx_srt_src, nrz_srt_src, nx, nz, n_src, n_rec;
    extern int **ix_rec_all, **iz_rec_all;
    extern float c_ref_src, c_ref_rec, sig_srt_ratio, r_srt_ratio, sig_srt_src, f0, dx, dz;
    extern float **rec_srt_coef;
    extern float ***rec_srt_coef_all;

    int nrx_srt_rec, nrz_srt_rec, ix, iz, is, ir, \
        x1, x2, z1, z2; // The range of the SRT region (receiver)
    float wl_ref_src, wl_ref_rec, sig_srt_rec, r_srt_src, r_srt_rec;

    // Reference wavelength for source/receiver regions
    wl_ref_src = c_ref_src / f0;
    wl_ref_rec = c_ref_rec / f0;

    // Gaussian coefficients (sigma) for source/receiver regions
    sig_srt_src = wl_ref_src * sig_srt_ratio;
    sig_srt_rec = wl_ref_rec * sig_srt_ratio;

    // Radius (r) of source/receiver regions
    r_srt_src = wl_ref_src * r_srt_ratio;
    r_srt_rec = wl_ref_rec * r_srt_ratio;
    nrx_srt_src = ceil(r_srt_src / dx);
    nrz_srt_src = ceil(r_srt_src / dz);
    nrx_srt_rec = ceil(r_srt_rec / dx);
    nrz_srt_rec = ceil(r_srt_rec / dz);

    // Memory allocation and initialization for the receiver SRT coefficients
    rec_srt_coef     = sf_floatalloc2(nz, nx);          // Memory allocation
    rec_srt_coef_all = sf_floatalloc3(nz, nx, n_src);   // Memory allocation

    #pragma omp parallel for private(is, ix, iz)
    for (is = 0; is < n_src; is++) {           // Initialization
        for (ix = 0; ix < nx; ix++) {
            for (iz = 0; iz < nz; iz++) {
                rec_srt_coef_all[is][ix][iz] = 1.;
            }
        }
    }

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {           // Initialization
        for (iz = 0; iz < nz; iz++) {
            rec_srt_coef[ix][iz] = 1.;
        }
    }

    // Set up the receiver SRT coefficients for all the sources
    for (is = 0; is < n_src; is++) {
        for (ir = 0; ir < n_rec; ir++) {
            if (inside_model(ix_rec_all[is][ir], iz_rec_all[is][ir])) {     // Receiver inside the model
                x1 = (ix_rec_all[is][ir] - nrx_srt_rec)     > 0  ? (ix_rec_all[is][ir] - nrx_srt_rec)     : 0;
                x2 = (ix_rec_all[is][ir] + nrx_srt_rec + 1) < nx ? (ix_rec_all[is][ir] + nrx_srt_rec + 1) : nx;
                z1 = (iz_rec_all[is][ir] - nrz_srt_rec)     > 0  ? (iz_rec_all[is][ir] - nrz_srt_rec)     : 0;
                z2 = (iz_rec_all[is][ir] + nrz_srt_rec + 1) < nz ? (iz_rec_all[is][ir] + nrz_srt_rec + 1) : nz;

                #pragma omp parallel for private(ix, iz)
                for (ix = x1; ix < x2; ix++) {
                    for (iz = z1; iz < z2; iz++) {
                        rec_srt_coef_all[is][ix][iz] *= (1 - exp((- pow((ix - ix_rec_all[is][ir]) * dx, 2) - pow((iz - iz_rec_all[is][ir]) * dz, 2)) / (2 * pow(sig_srt_rec, 2))));
                    }
                }
            } else {    // Receiver outside the model
                continue;
            }
        }
    }
}