/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  update_wfvar.c: Update wavefield state variables at each time step
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <fd.h>

void update_wfvar()
/*< Update wavefield state variables at each time step >*/
{
    update_ux();    // Update the particle velocity ux
    update_uz();    // Update the particle velocity uz
    update_rx();    // Update the acoustic density rx
    update_rz();    // Update the acoustic density rz
    update_p();     // Update the acoustic pressure p
}