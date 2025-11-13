/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  init_wfvar.c: Initialize wavefield state variables 
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void init_wfvar()
/*< Initialize wavefield state variables >*/
{
    extern int nx, nz;
    extern float **ux_sgx, **uz_sgz, **rx, **rz, **p, **dp, **dux, **duz;

    memset(ux_sgx[0], 0, nz * nx * sizeof(float));
    memset(uz_sgz[0], 0, nz * nx * sizeof(float));
    memset(rx[0]    , 0, nz * nx * sizeof(float));
    memset(rz[0]    , 0, nz * nx * sizeof(float));
    memset(p[0]     , 0, nz * nx * sizeof(float));
    memset(dp[0]    , 0, nz * nx * sizeof(float));
    memset(dux[0]   , 0, nz * nx * sizeof(float));
    memset(duz[0]   , 0, nz * nx * sizeof(float));
}
