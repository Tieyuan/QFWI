/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_output_rtm.c: Set up the output files (Reverse-time migration)
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_output_rtm()
/*< Set up the output files (Reverse-time migration) >*/
{
    extern int nx, nz;
    extern float dx, dz, ox, oz;
    extern sf_file F_img;

    // The output file for the migration image
    sf_putint(   F_img, "n1",     nz);
    sf_putfloat( F_img, "d1",     dz);
    sf_putfloat( F_img, "o1",     oz);
    sf_putstring(F_img, "label1", "z");
    sf_putstring(F_img, "unit1",  "m");

    sf_putint(   F_img, "n2",     nx);
    sf_putfloat( F_img, "d2",     dx);
    sf_putfloat( F_img, "o2",     ox);
    sf_putstring(F_img, "label2", "x");
    sf_putstring(F_img, "unit2",  "m");
}