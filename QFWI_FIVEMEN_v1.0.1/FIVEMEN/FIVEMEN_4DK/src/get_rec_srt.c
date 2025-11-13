/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  get_rec_srt.c: Get the receiver SRT coefficients for the current source
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/

void get_rec_srt()
/*< Get the receiver SRT coefficients for the current source >*/
{
    extern int i_src, nx, nz;
    extern float **rec_srt_coef;
    extern float ***rec_srt_coef_all;

    int ix, iz;
    
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            rec_srt_coef[ix][iz] = rec_srt_coef_all[i_src][ix][iz];
        }
    }
}