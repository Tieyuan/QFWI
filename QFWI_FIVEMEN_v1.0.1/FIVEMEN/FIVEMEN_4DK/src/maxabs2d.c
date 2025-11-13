/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  maxabs2d.c: Find the maximum value of a 2-d array
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/14/2020
--------------------------------------------------------------------------------*/

#include <math.h>

void maxabs2d(int n1, int n2, float **d, float *m)
/*< Find the maximum absolute value of a 2-d array >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      n1: number of elements in the 1st axis of the 2-D array
     *      n2: number of elements in the 2st axis of the 2-D array
     *      d:  2-D array of size [n1, n2]
     *  Output
     *      m: maximum absolute value of d
    ----------------------------------------------------------------------------*/

    int i1, i2;

    *m = 0;
    for (i1 = 0; i1 < n1; i1++) {
        for (i2 = 0; i2 < n2; i2++) {
            if (fabs(d[i1][i2]) > *m)   *m = fabs(d[i1][i2]);
        }
    }
}