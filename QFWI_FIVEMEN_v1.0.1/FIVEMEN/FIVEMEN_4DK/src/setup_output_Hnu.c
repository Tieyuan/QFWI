/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_output_Hnu.c: Set up the output files (Hessian-vector product)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/04/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_output_Hnu()
/*< Set up the output files (Hessian-vector product) >*/
{
    extern int nx, nz;
    extern float dx, dz, ox, oz;
    extern sf_file F_Hnuc, F_Hnug;

    // The output file for the velocity (c) part of the Hessian-vector product
    sf_putint(   F_Hnuc, "n1",     nz);
    sf_putfloat( F_Hnuc, "d1",     dz);
    sf_putfloat( F_Hnuc, "o1",     oz);
    sf_putstring(F_Hnuc, "label1", "z");
    sf_putstring(F_Hnuc, "unit1",  "m");

    sf_putint(   F_Hnuc, "n2",     nx);
    sf_putfloat( F_Hnuc, "d2",     dx);
    sf_putfloat( F_Hnuc, "o2",     ox);
    sf_putstring(F_Hnuc, "label2", "x");
    sf_putstring(F_Hnuc, "unit2",  "m");

    // The output file for the attenuation (gamma) part of the Hessian-vector product
    sf_putint(   F_Hnug, "n1",     nz);
    sf_putfloat( F_Hnug, "d1",     dz);
    sf_putfloat( F_Hnug, "o1",     oz);
    sf_putstring(F_Hnug, "label1", "z");
    sf_putstring(F_Hnug, "unit1",  "m");

    sf_putint(   F_Hnug, "n2",     nx);
    sf_putfloat( F_Hnug, "d2",     dx);
    sf_putfloat( F_Hnug, "o2",     ox);
    sf_putstring(F_Hnug, "label2", "x");
    sf_putstring(F_Hnug, "unit2",  "m");
}