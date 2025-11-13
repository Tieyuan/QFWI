/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  gen_src_2f.c: Generate the 2nd-order forward source
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 02/27/2021
--------------------------------------------------------------------------------*/

#include <rsf.h>
#include <fftw3.h>
#include <fd.h>

void gen_src_2f(float **nuc, float **nug)
/*< Generate the 2nd-order forward source >*/
{
    /*----------------------------------------------------------------------------
     *  L mu2 = - < nu, dL/dm p >_M
    ----------------------------------------------------------------------------*/

    extern bool verb, prog, srt, domker;
    extern int nx, nz, nt, i_src, x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src, pid;
    extern int *ix_src, *iz_src;
    extern float dx, dz, dt, sig_srt_src, ft_scale;
    extern float **c, **k, **k2, **k3, **d2pdt2, **Pp, **rho;
    extern float ***s_p, ***c_dLdm, ***src_2f, ***src_2f_p;
    extern fftwf_complex *ft_px, *ft_dpx, *ft_l1px, *ft_l3px, *ft_l1dpx, *ft_l2dpx, \
                         *ft_pk, *ft_dpk, *ft_l1pk, *ft_l3pk, *ft_l1dpk, *ft_l2dpk;
    extern fftwf_plan ft_f_px, ft_f_dpx, ft_i_l1pk, ft_i_l3pk, ft_i_l1dpk, ft_i_l2dpk;

    int ix, iz, it;

    // Zero initialization
    memset(src_2f[0][0], 0, nz * nx * nt * sizeof(float));
    if (pid == 0 && verb && prog)       print_action(3);
    
    // Time Loop
    for (it = 1; it < nt - 1; it++) {

        if (pid == 0 && verb && prog)   print_progress(it - 1, nt - 2);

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
                // Velocity (c) part
                Pp[ix][iz]      = c_dLdm[ix][iz][0] * d2pdt2[ix][iz];                               // dL0/dc
                if (!domker) {
                    Pp[ix][iz] += c_dLdm[ix][iz][1] * creal(ft_l1px[iz + nz * ix])  / ft_scale;     // dL1/dc (1st term)
                    Pp[ix][iz] += c_dLdm[ix][iz][2] * creal(ft_l3px[iz + nz * ix])  / ft_scale;     // dL2/dc (2nd term)
                    Pp[ix][iz] += c_dLdm[ix][iz][3] * creal(ft_l1dpx[iz + nz * ix]) / ft_scale;     // dL2/dc 
                }
                src_2f[it][ix][iz] += -Pp[ix][iz] * nuc[ix][iz];                                    // Interaction with nu

                // Attenuation (gamma) part
                Pp[ix][iz]      = c_dLdm[ix][iz][6] * creal(ft_l1dpx[iz + nz * ix]) / ft_scale;     // dL2/dgamma (1st term)
                Pp[ix][iz]     += c_dLdm[ix][iz][7] * creal(ft_l2dpx[iz + nz * ix]) / ft_scale;     // dL2/dgamma (2nd term)
                if (!domker) {
                    Pp[ix][iz] += c_dLdm[ix][iz][4] * creal(ft_l1px[iz + nz * ix])  / ft_scale;     // dL1/dgamma (1st term)
                    Pp[ix][iz] += c_dLdm[ix][iz][5] * creal(ft_l3px[iz + nz * ix])  / ft_scale;     // dL1/dgamma (2nd term)
                }
                src_2f[it][ix][iz] += -Pp[ix][iz] * nug[ix][iz];                                    // Interaction with nu                
            }
        }

        // Apply SRT for the wavefield-type source
        if (srt) {
            apply_srt_src_mat(x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src, ix_src[i_src], iz_src[i_src], dx, dz, sig_srt_src, src_2f[it]);
        }
    }

    // Convert to pressure source
    conv2psrc_wf(nx, nz, nt ,dt, c, rho, src_2f, src_2f_p);
}
