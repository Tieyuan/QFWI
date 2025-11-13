/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  apply_srt_src_vec.c: Apply SRT (source) for a 1-D vector (for FFT)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/03/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>

void apply_srt_src_vec(int x1, int x2, int z1, int z2, int ix_src, int iz_src, int nz, \
                       float dx, float dz, float sig, fftwf_complex *w)
/*< Apply SRT (source) for a 1-D vector (for FFT) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      x1:     left boundary of the SRT region
     *      x2:     right boundary of the SRT region
     *      z1:     top boundary of the SRT region
     *      z2:     bottom boundary of the SRT region
     *      ix_src: x-coordinate index of the source
     *      iz_src: z-coordinate index of the source
     *      nz:     number of grid points in z-axis
     *      dx:     x-axis interval
     *      dz:     z-axis interval
     *      sig:    Gaussian coefficient
     *      w:      wavefield variable (1-D vector)
     *  Output
     *      w:      wavefield variable (1-D vector) after SRT
    ----------------------------------------------------------------------------*/

    int ix, iz;

    #pragma omp parallel for private(ix, iz)
    for (ix = x1; ix < x2; ix++) {
        for (iz = z1; iz < z2; iz++) {
            w[iz + nz * ix]  = w[iz + nz * ix]  * (1 - exp((- pow((ix - ix_src) * dx, 2) - pow((iz - iz_src) * dz, 2)) / (2 * pow(sig, 2))));
        }
    }
}