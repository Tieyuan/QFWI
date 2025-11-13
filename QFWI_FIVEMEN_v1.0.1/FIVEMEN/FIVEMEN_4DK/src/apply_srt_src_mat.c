/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  apply_srt_src_mat.c: Apply SRT (source) for a 2-D matrix
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/03/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void apply_srt_src_mat(int x1, int x2, int z1, int z2, int ix_src, int iz_src, \
                       float dx, float dz, float sig, float **w)
/*< Apply SRT (source) for a 2-D matrix >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      x1:     left boundary of the SRT region
     *      x2:     right boundary of the SRT region
     *      z1:     top boundary of the SRT region
     *      z2:     bottom boundary of the SRT region
     *      ix_src: x-coordinate index of the source
     *      iz_src: z-coordinate index of the source
     *      dx:     x-axis interval
     *      dz:     z-axis interval
     *      sig:    Gaussian coefficient
     *      w:      wavefield variable (2-D matrix)
     *  Output
     *      w:      wavefield variable (2-D matrix) after SRT
    ----------------------------------------------------------------------------*/

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = x1; ix < x2; ix++) {
        for (iz = z1; iz < z2; iz++) {
            w[ix][iz] = w[ix][iz] * (1 - exp((- pow((ix - ix_src) * dx, 2) - pow((iz - iz_src) * dz, 2)) / (2 * pow(sig, 2))));
        }
    }
}