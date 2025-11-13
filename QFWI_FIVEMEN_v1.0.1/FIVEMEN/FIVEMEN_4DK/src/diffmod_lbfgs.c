/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  diffmod_lbfgs.c: Compute the model difference between iterations for the L-BFGS method
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 03/04/2021
--------------------------------------------------------------------------------*/
#include <fd.h>
#include <math.h>

void diffmod_lbfgs()
/*< Compute the model difference between iterations for the L-BFGS method >*/
{
    
    extern int nx, nz, i_opt, n_pml;
    extern float **c, **gam, **c_bak, **gam_bak, **opt_dm_c, **opt_dm_g;

    if (i_opt == 4) {
        update_array_2d(nx, nz, -1, c,   c_bak,   opt_dm_c);
        update_array_2d(nx, nz, -1, gam, gam_bak, opt_dm_g);
        wipe_sponge(nx, nz, n_pml, opt_dm_c, opt_dm_c);
        wipe_sponge(nx, nz, n_pml, opt_dm_g, opt_dm_g);
    }    
}
