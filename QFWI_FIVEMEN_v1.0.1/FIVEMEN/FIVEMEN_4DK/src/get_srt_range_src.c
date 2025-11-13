/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  get_srt_range_src.c: Get the source SRT range (index)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/03/2020
--------------------------------------------------------------------------------*/

void get_srt_range_src()
/*< Get the source SRT range (index) >*/
{
    extern int nx, nz, i_src, nrx_srt_src, nrz_srt_src, x1_srt_src, x2_srt_src, z1_srt_src, z2_srt_src;
    extern int *ix_src, *iz_src;

    x1_srt_src = (ix_src[i_src] - nrx_srt_src)     > 0  ? (ix_src[i_src] - nrx_srt_src)     : 0;
    x2_srt_src = (ix_src[i_src] + nrx_srt_src + 1) < nx ? (ix_src[i_src] + nrx_srt_src + 1) : nx;
    z1_srt_src = (iz_src[i_src] - nrz_srt_src)     > 0  ? (iz_src[i_src] - nrz_srt_src)     : 0;
    z2_srt_src = (iz_src[i_src] + nrz_srt_src + 1) < nz ? (iz_src[i_src] + nrz_srt_src + 1) : nz;
}