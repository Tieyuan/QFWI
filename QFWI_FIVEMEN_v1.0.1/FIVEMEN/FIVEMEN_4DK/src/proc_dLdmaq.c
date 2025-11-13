/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  proc_dLdmaq.c: Process a 3-slice wavefield snapshot buffer to get (dL/dm) q
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 10/12/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>
#include <fd.h>

void proc_dLdmaq(float ***buf3p, float **dLdcaq, float **dLdgaq)
/*< Process a 3-slice wavefield snapshot buffer to get (dL/dm) q >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      buf3p:  3-slice wavefield snapshot buffer (time-reversed)
     *  Output
     *      dLdcaq: Processed wavefield (dL/dc)* q of the center slice
     *      dLdgaq: Processed wavefield (dL/dg)* q of the center slice
    ----------------------------------------------------------------------------*/

    extern bool srt, domker;
    extern int nx, nz;
    extern float dt, ft_scale;
    extern float **k, **k2, **k3, **d2pdt2, **rec_srt_coef;
    extern float ***c_dLdma;
    extern fftwf_complex *ft_px, *ft_dpx, *ft_l1px, *ft_l3px, *ft_l1dpx, *ft_l2dpx, \
                         *ft_pk, *ft_dpk, *ft_l1pk, *ft_l3pk, *ft_l1dpk, *ft_l2dpk;
    extern fftwf_plan ft_f_px, ft_f_dpx, ft_i_l1pk, ft_i_l3pk, ft_i_l1dpk, ft_i_l2dpk;

    int ix, iz;

    // Extract q, dq/dt and d2q/dt2 (as d2pdt2) and apply SRT (receiver) to prepare for FFT
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if (!domker) {
                ft_px[iz + nz * ix] = buf3p[1][ix][iz] * (rec_srt_coef[ix][iz] * srt + (1 - srt));
            }
            ft_dpx[iz + nz * ix] = (buf3p[0][ix][iz] - buf3p[2][ix][iz]) / (2 * dt) * (rec_srt_coef[ix][iz] * srt + (1 - srt));
            d2pdt2[ix][iz] = (buf3p[0][ix][iz] - 2 * buf3p[1][ix][iz] + buf3p[2][ix][iz]) / (dt * dt) * (rec_srt_coef[ix][iz] * srt + (1 - srt));
        }
    }

    // Compute fractional Laplacians in k-space
    if (!domker)    fftwf_execute(ft_f_px);
    fftwf_execute(ft_f_dpx);
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if (!domker) {
                ft_l1pk[iz + nz * ix]  = ft_pk[iz + nz * ix]  * k[ix][iz];
                ft_l3pk[iz + nz * ix]  = ft_pk[iz + nz * ix]  * k3[ix][iz];
            }
            ft_l1dpk[iz + nz * ix] = ft_dpk[iz + nz * ix] * k[ix][iz];
            ft_l2dpk[iz + nz * ix] = ft_dpk[iz + nz * ix] * k2[ix][iz];
        }
    }
    if (!domker) {
        fftwf_execute(ft_i_l1pk);
        fftwf_execute(ft_i_l3pk);
    }
    fftwf_execute(ft_i_l1dpk);
    fftwf_execute(ft_i_l2dpk);

    // Compute processed wavefield (dL/dm)* q
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            // Velocity (c) part
            dLdcaq[ix][iz]      = c_dLdma[ix][iz][0] * d2pdt2[ix][iz];                               // (dL0/dc)*
            if (!domker) {
                dLdcaq[ix][iz] += c_dLdma[ix][iz][1] * creal(ft_l1px[iz + nz * ix])  / ft_scale;     // (dL1/dc)* (1st term)
                dLdcaq[ix][iz] += c_dLdma[ix][iz][2] * creal(ft_l3px[iz + nz * ix])  / ft_scale;     // (dL2/dc)* (2nd term)
                dLdcaq[ix][iz] += c_dLdma[ix][iz][3] * creal(ft_l1dpx[iz + nz * ix]) / ft_scale;     // (dL2/dc)*
            }

            // Attenuation (gamma) part
            dLdgaq[ix][iz]      = c_dLdma[ix][iz][6] * creal(ft_l1dpx[iz + nz * ix]) / ft_scale;     // (dL2/dgamma)* (1st term)
            dLdgaq[ix][iz]     += c_dLdma[ix][iz][7] * creal(ft_l2dpx[iz + nz * ix]) / ft_scale;     // (dL2/dgamma)* (2nd term)
            if (!domker) {
                dLdgaq[ix][iz] += c_dLdma[ix][iz][4] * creal(ft_l1px[iz + nz * ix])  / ft_scale;     // (dL1/dgamma)* (1st term)
                dLdgaq[ix][iz] += c_dLdma[ix][iz][5] * creal(ft_l3px[iz + nz * ix])  / ft_scale;     // (dL1/dgamma)* (2nd term)
            }
        }
    }
}