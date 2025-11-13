/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inside_model.c: Determine if a grid point is within the model domain
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

bool inside_model(int ix, int iz)
/*< Determine if a grid point is within the model domain >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      ix: x-coordinate index
     *      iz: z-coordinate index
     *  Output
     *      w:  true (inside model) | false (outside model)
    ----------------------------------------------------------------------------*/
    extern int nx, nz, n_pml;

    if ((ix >= n_pml) && (ix <= nx - n_pml - 1) && (iz >= n_pml) && (iz <= nz - n_pml - 1)) {
        return true;
    }
    else {
        return false;
    }
}