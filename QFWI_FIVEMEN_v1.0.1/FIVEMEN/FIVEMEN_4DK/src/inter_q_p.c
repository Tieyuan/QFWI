/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inter_q_p.c: Wavefield interaction (q and p) at the current time step 
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fftw3.h>
#include <fd.h>

void inter_q_p(float ***s_p, float ***s_q, float **img)
/*< Wavefield interaction (q and p) at the current time step >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      it:    time step index
     *      s_p:   wavefield snapshot of p
     *      s_q:   wavefield snapshot of q (time-reversed)
     *  Output
     *      img:   migration image
     * 
     *  Theory:
     *      img = <q, p>_U  (cross-correlation imaging condition)
    ----------------------------------------------------------------------------*/
    
    extern int nx, nz, nt, it;
    extern float dt;
    int ix, iz;

    // Apply the cross-correlation imaging condition
    #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            img[ix][iz] += s_p[it][ix][iz] * s_q[nt - 1 - it][ix][iz] * dt;
        }
    }
}