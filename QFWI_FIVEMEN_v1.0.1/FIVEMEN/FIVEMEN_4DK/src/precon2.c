/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  precon2.c: Apply the (multiparameter) preconditioner
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/03/2021
--------------------------------------------------------------------------------*/

void precon2(int nx, int nz, float **m_c, float **m_g, float ***PC, float **Pm_c, float **Pm_g)
/*< Apply the (multiparameter) preconditioner >*/
{
    int ix, iz;
    float tmp_m_c, tmp_m_g;

    // #pragma omp parallel for private(ix, iz)
    for (ix = 0; ix < nx; ix++) {
        for (iz = 0; iz < nz; iz++) {
            tmp_m_c = m_c[ix][iz];
            tmp_m_g = m_g[ix][iz];
            Pm_c[ix][iz] = PC[0][ix][iz] * tmp_m_c + PC[1][ix][iz] * tmp_m_g;
            Pm_g[ix][iz] = PC[2][ix][iz] * tmp_m_c + PC[3][ix][iz] * tmp_m_g;
        }
    }
}