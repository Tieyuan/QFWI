/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  apply_srt_K.c: Apply SRT (both source and receiver regions) on the kernel
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/14/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void apply_srt_K(float **K)
/*< Apply SRT (both source and receiver regions) on the kernel >*/
{
    extern int nx, nz, i_src, x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src;
    extern int *ix_src, *iz_src;
    extern float dx, dz, sig_srt_src;
    extern float **rec_srt_coef;

    int ix, iz;

    // Source region
    apply_srt_src_mat(x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src, ix_src[i_src], iz_src[i_src], dx, dz, sig_srt_src, K);

    // Receiver region
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            K[ix][iz] = rec_srt_coef[ix][iz] * K[ix][iz];
        }
    }
}