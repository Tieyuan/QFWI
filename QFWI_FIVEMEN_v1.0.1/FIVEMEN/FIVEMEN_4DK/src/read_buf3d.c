/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  read_buf3d.c: Read a 3-D array from a buffer
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/16/2020
--------------------------------------------------------------------------------*/

void read_buf3d(int n1, int n2, int n3, int i_batch, float ****buf, float ***dat)
/*< Read a 3-D array from a buffer >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      n1:      number of elements in the 1st axis of the 3-D array
     *      n2:      number of elements in the 2nd axis of the 3-D array
     *      n3:      number of elements in the 3rd axis of the 3-D array
     *      i_batch: batch index
     *      buf:     buffer for the 3-D array
     *  Output
    *       dat:     3-D array of size [n1, n2, n3]
    ----------------------------------------------------------------------------*/

    int i1, i2, i3;

    #pragma omp parallel for private(i1, i2, i3)
    for (i1 = 0; i1 < n1; i1++) {
        for (i2 = 0; i2 < n2; i2++) {
            for (i3 = 0; i3 < n3; i3++) {
                dat[i1][i2][i3] = buf[i_batch][i1][i2][i3];
            }
        }
    }
}