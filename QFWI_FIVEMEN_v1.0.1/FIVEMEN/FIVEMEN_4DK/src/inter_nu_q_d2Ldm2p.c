/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inter_nu_q_d2Ldm2p.c: Wavefield interaction (nu, q and d^2L/dm^2 p) at the current time step
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>
#include <fd.h>

void inter_nu_q_d2Ldm2p(float **nuc, float **nug, float ***s_p, float ***s_q, float **K_c, float **K_g)
/*< Wavefield interaction (nu, q and d^2L/dm^2 p) at the current time step >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      it:    time step index
     *      nuc:   model space vector (velocity part)
     *      nug:   model space vector (attenuation part)
     *      s_p:   wavefield snapshot of p
     *      s_q:   wavefield snapshot of q (time-reversed)
     *  Output
     *      K_c:   interaction kernel (velocity part)
     *      K_g:   interaction kernel (attenuation part)
     * 
     *  Theory:
     *      K = - <nu, <q, d^2L/dm^2 p>_U >_M
    ----------------------------------------------------------------------------*/

    extern bool srt, domker;
    extern int nx, nz, nt, i_src, it, x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src;
    extern int *ix_src, *iz_src;
    extern float dx, dz, dt, sig_srt_src, ft_scale;
    extern float **k, **k2, **k3, **d2pdt2, **Pp;
    extern float ***c_d2Ldm2;
    extern fftwf_complex *ft_px, *ft_dpx, *ft_l1px, *ft_l3px, *ft_l1dpx, *ft_l2dpx, \
                         *ft_pk, *ft_dpk, *ft_l1pk, *ft_l3pk, *ft_l1dpk, *ft_l2dpk;
    extern fftwf_plan ft_f_px, ft_f_dpx, ft_i_l1pk, ft_i_l3pk, ft_i_l1dpk, ft_i_l2dpk;

    int ix, iz;

    // Extract p, dp/dt and d2p/dt2 and prepare FFT
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            if (!domker) {
                ft_px[iz + nz * ix] = s_p[it][ix][iz];
            }
            ft_dpx[iz + nz * ix] = (s_p[it+1][ix][iz] - s_p[it-1][ix][iz]) / (2 * dt);
            d2pdt2[ix][iz] = (s_p[it+1][ix][iz] - 2*s_p[it][ix][iz] + s_p[it-1][ix][iz]) / (dt*dt);
        }
    }

    // Apply SRT for p, dp/dt, d2p/dt2
    if (srt) {
        if (!domker) {
            apply_srt_src_vec(x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src, ix_src[i_src], iz_src[i_src], nz, dx, dz, sig_srt_src, ft_px);
        }
        apply_srt_src_vec(x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src, ix_src[i_src], iz_src[i_src], nz, dx, dz, sig_srt_src, ft_dpx);
        apply_srt_src_mat(x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src, ix_src[i_src], iz_src[i_src], dx, dz, sig_srt_src, d2pdt2);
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

    // Compute processed wavefield (dL/dm p) and take the interaction
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            // d^2L / dc^2
            Pp[ix][iz]      = c_d2Ldm2[ix][iz][0] * d2pdt2[ix][iz];                                     // d^2L0 / dc^2
            if (!domker) {
                Pp[ix][iz] += c_d2Ldm2[ix][iz][1] * creal(ft_l1px[iz + nz * ix])  / ft_scale;           // d^2L1 / dc^2
                Pp[ix][iz] += c_d2Ldm2[ix][iz][2] * creal(ft_l1dpx[iz + nz * ix]) / ft_scale;           // d^2L2 / dc^2
            }
            K_c[ix][iz] += -Pp[ix][iz] * s_q[nt - 1 - it][ix][iz] * nuc[ix][iz] * dt / dx / dz;         // Interaction

            // d^2L / dc dgamma
            Pp[ix][iz]      = c_d2Ldm2[ix][iz][5] * creal(ft_l1dpx[iz + nz * ix]) / ft_scale;           // d^2L2 / dc dgamma
            if (!domker) {
                Pp[ix][iz] += c_d2Ldm2[ix][iz][3] * creal(ft_l1px[iz + nz * ix])  / ft_scale;           // d^2L1 / dc dgamma (1st term)
                Pp[ix][iz] += c_d2Ldm2[ix][iz][4] * creal(ft_l3px[iz + nz * ix])  / ft_scale;           // d^2L1 / dc dgamma (2nd term)
            }
            K_c[ix][iz] += -Pp[ix][iz] * s_q[nt - 1 - it][ix][iz] * nug[ix][iz] * dt / dx / dz;     // Interaction
            K_g[ix][iz] += -Pp[ix][iz] * s_q[nt - 1 - it][ix][iz] * nuc[ix][iz] * dt / dx / dz;     // Interaction

            // d^2L / dgamma^2
            Pp[ix][iz]  = c_d2Ldm2[ix][iz][6] * creal(ft_l2dpx[iz + nz * ix]) / ft_scale;               // d^2L2 / dgamma^2
            K_g[ix][iz] += -Pp[ix][iz] * s_q[nt - 1 - it][ix][iz] * nug[ix][iz] * dt / dx / dz;         // Interaction
        }
    }
}