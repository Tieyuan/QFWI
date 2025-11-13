/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  buf2d.c: Save a 2-D array to a buffer
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/14/2020
--------------------------------------------------------------------------------*/

void buf2d(int n1, int n2, int i_batch, float **dat, float ***buf)
/*< Save a 2-D array to a buffer >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      n1: number of elements in the 1st axis of the 2-D array
     *      n2: number of elements in the 2nd axis of the 2-D array
     *      i_batch: batch index
     *      dat: 2-D array of size [n1, n2]
     *  Output
     *      buf: buffer for the 2-D array
    ----------------------------------------------------------------------------*/

    int i1, i2;

    #pragma omp parallel for private(i1, i2)
    for (i1 = 0; i1 < n1; i1++) {
        for (i2 = 0; i2 < n2; i2++) {
            buf[i_batch][i1][i2] = dat[i1][i2];
        }
    }
}