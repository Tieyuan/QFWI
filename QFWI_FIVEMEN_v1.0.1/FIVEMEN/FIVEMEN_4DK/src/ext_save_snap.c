/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  ext_save_snap.c: Extract wavefield snapshots and save on the disk
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/27/2020
--------------------------------------------------------------------------------*/
#include <stdio.h>

void ext_save_snap(FILE *F)
/*< Extract wavefield snapshots and save on the disk >*/
{
    extern int nx, nz;
    extern float **p;
    int ix;

    for (ix = 0; ix < nx; ix++)     fwrite(p[ix], sizeof(float), nz, F);
}