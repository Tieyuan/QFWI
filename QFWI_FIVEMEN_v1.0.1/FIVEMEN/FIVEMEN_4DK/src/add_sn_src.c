/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  add_sn_src.c: Add snapshot-type source
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/27/2020
--------------------------------------------------------------------------------*/
void add_sn_src(float **fp)
/*< Add snapshot-type source >*/
{
    extern int nx, nz;
    extern float dx, dz;
    extern float **p;

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            p[ix][iz] += fp[ix][iz] / dx / dz;
        }
    }
}