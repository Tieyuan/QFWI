/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  bmpslc.c: Born-based multiparameter step length computation (2 parameters)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Author: Donggeon Kim <dqk5671@psu.edu>
 *  Last update: 11/03/2025
--------------------------------------------------------------------------------*/
#include <rsf.h>

void bmpslc2(int i_ls, float *c_ls, float *a1, float *a2)
/*< Born-based multiparameter step length computation (2 parameters) >*/
{
    /*----------------------------------------------------------------------------
     *  Input 
     *      i_ls: line search method (1-coupled, 2-preferred coupled, 3-separate, 4-single scalar; shared step for both parameters)
     *      c_ls: line search linear system coefficients
     *  Output
     *      a1: optimal step length of the 1st media parameter
     *      a2: optimal step length of the 2nd media parameter
     *  Theory
     *      c[0] * a1 + c[1] * a2 = c[2]
     *      c[3] * a1 + c[4] * a2 = c[5]
     * 
     *      a1 = (c[4] * c[2] - c[1] * c[5]) / (c[0] * c[4] - c[3] * c[1])
     *      a2 = (c[0] * c[5] - c[3] * c[2]) / (c[0] * c[4] - c[3] * c[1])
     *      If i_ls == 4 (single scalar), enforce a1 = a2 = a and use a common step:
     *      a = c[2]/c[0] = c[5]/c[4]  (perform single born modeling of simultaneous velocity and attenuation perturbations ).
    ----------------------------------------------------------------------------*/

    extern bool upc, upg;
    extern int pid;

    // // GXTEST
    // int i;
    // if (pid == 0) {
    //     for (i = 0; i < 6; i ++) {
    //         fprintf(stderr, "c_ls[%d] = %E\n", i, c_ls[i]);
    //     }
    // }
    // // GXTEST
    
    if (pid == 0) {
        if (upc && upg) {
            if (i_ls == 1) {
                *a1 = (c_ls[4] * c_ls[2] - c_ls[1] * c_ls[5]) / (c_ls[0] * c_ls[4] - c_ls[3] * c_ls[1]);
                *a2 = (c_ls[0] * c_ls[5] - c_ls[3] * c_ls[2]) / (c_ls[0] * c_ls[4] - c_ls[3] * c_ls[1]);
            }
            else if (i_ls == 2) {
                *a1 = (c_ls[4] * c_ls[2] - c_ls[1] * c_ls[5]) / (c_ls[0] * c_ls[4] - c_ls[3] * c_ls[1]);
                *a2 = (c_ls[0] * c_ls[5] - c_ls[3] * c_ls[2]) / (c_ls[0] * c_ls[4] - c_ls[3] * c_ls[1]);
                if ((*a1 < 0) || (*a2 < 0)) {
                    *a1 = c_ls[2] / c_ls[0];
                    *a2 = c_ls[5] / c_ls[4];
                }
            } else if (i_ls == 3) {
                *a1 = c_ls[2] / c_ls[0];
                *a2 = c_ls[5] / c_ls[4];
            } else if (i_ls == 4) {
                *a1 = c_ls[2] / c_ls[0];
                *a2 = c_ls[5] / c_ls[4];
            }            
        }
        else if (upc && (!upg)) {
            *a1 = c_ls[2] / c_ls[0];
            *a2 = 0.;
        }
        else if ((!upc) && (upg)) {
            *a1 = 0.;
            *a2 = c_ls[5] / c_ls[4];
        }
    }    
}
