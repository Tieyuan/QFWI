/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  linear_fitting.c: Least square linear fitting to determine the slope
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/09/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
void linear_fitting(int n, float *x, float *y, float *m)
/*< Least square linear fitting to determine the slope >*/
{
    /*----------------------------------------------------------------------------
     *  Input 
     *      n: length of the vector
     *      x: x-axis coordinates of the samples
     *      y: y-axis coordinates of the samples
     *  Output
     *      m: slope of the fitted line
     *  Theory
     *           n * sum[1, n](x_i * y_i) - sum[1, n](x_i) * sum[1, n](y_i)
     *      m = ------------------------------------------------------------
     *                n * sum[1, n](x_i ^ 2) - (sum[1, n](x_i)) ^ 2
     *
    ----------------------------------------------------------------------------*/

    int i;
    float sum_x, sum_y, sum_xy, sum_x2;

    sum_x  = 0.;
    sum_y  = 0.;
    sum_xy = 0.;
    sum_x2 = 0.;

    for (i = 0; i < n; i++) {
        sum_x  = sum_x  + x[i];
        sum_y  = sum_y  + y[i];
        sum_xy = sum_xy + x[i] * y[i];
        sum_x2 = sum_x2 + x[i] * x[i];
    }

    *m = (n * sum_xy - sum_x * sum_y) / (n * sum_x2 - sum_x * sum_x);
}