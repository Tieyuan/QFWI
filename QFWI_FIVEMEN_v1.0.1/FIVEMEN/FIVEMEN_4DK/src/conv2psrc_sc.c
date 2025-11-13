/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  conv2psrc_sc.c: Convert to pressure source (scattered sources)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/19/2021
--------------------------------------------------------------------------------*/

#include <math.h>
#include <fd.h>

void conv2psrc_sc(int nt, int n_rec, int n_pml, int *ix_rec, int *iz_rec, float dt, float **c, float **rho, float **f, float **fp)
/*< Convert to pressure source (scattered sources) >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      nt:     number of source time steps
     *      n_rec:  number of receivers
     *      n_pml:  pml layer depth
     *      ix_rec: x-axis index of the receivers
     *      iz_rec: z-axis index of the receivers
     *      dt:     source time interval
     *      c:      velocity model
     *      f:      original source (RHS of the wave equation)
     *  Output
     *      fp:     pressure source
     * 
     *  Relation: f = 1 / c^2 * (d^2 fp / dt^2)
    ----------------------------------------------------------------------------*/

    int i_rec, it;
    float dfpdt;

    // #pragma omp parallel for private(i_rec, dfpdt, it)
    for (i_rec = 0; i_rec < n_rec; i_rec++) {
        fp[0][i_rec] = 0.;
        dfpdt = 0.;
        
        if (inside_model_rec(i_rec)) {
            for (it = 0; it < nt - 1; it++) {
                //dfpdt += f[it][i_rec] * pow(c[ix_rec[i_rec]][iz_rec[i_rec]], 2) * dt;
                dfpdt += f[it][i_rec] * dt;
                fp[it + 1][i_rec] = fp[it][i_rec] + dfpdt * dt;
            }
        } else {
            for (it = 0; it < nt - 1; it++) {
                fp[it + 1][i_rec] = 0.;
            }
        }
    }
}
