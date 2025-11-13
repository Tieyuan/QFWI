/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_output_Hes.c: Set up the output files (explicit Hessian matrix computation)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 09/02/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_output_Hes()
/*< Set up the output files (Hessian) >*/
{
    extern int nx, nz, nx0, nz0, n_src;
    extern float dx, dz, ox, oz;
    extern sf_file F_Hescc, F_Hesgc, F_Hescg, F_Hesgg;

    // The output file for the Hcc
    sf_putint(   F_Hescc, "n1",     nz);
    sf_putfloat( F_Hescc, "d1",     dz);
    sf_putfloat( F_Hescc, "o1",     oz);
    sf_putstring(F_Hescc, "label1", "z");
    sf_putstring(F_Hescc, "unit1",  "m");

    sf_putint(   F_Hescc, "n2",     nx);
    sf_putfloat( F_Hescc, "d2",     dx);
    sf_putfloat( F_Hescc, "o2",     ox);
    sf_putstring(F_Hescc, "label2", "x");
    sf_putstring(F_Hescc, "unit2",  "m");

    sf_putint(   F_Hescc, "n3",     nx0 * nz0);
    sf_putfloat( F_Hescc, "d3",     1);
    sf_putfloat( F_Hescc, "o3",     0);
    sf_putstring(F_Hescc, "label3", "index");
    sf_putstring(F_Hescc, "unit3",  "1");

    sf_putint(   F_Hescc, "n4",     n_src);
    sf_putfloat( F_Hescc, "d4",     1);
    sf_putfloat( F_Hescc, "o4",     0);
    sf_putstring(F_Hescc, "label4", "source");
    sf_putstring(F_Hescc, "unit4",  "1");


    // The output file for the Hgc
    sf_putint(   F_Hesgc, "n1",     nz);
    sf_putfloat( F_Hesgc, "d1",     dz);
    sf_putfloat( F_Hesgc, "o1",     oz);
    sf_putstring(F_Hesgc, "label1", "z");
    sf_putstring(F_Hesgc, "unit1",  "m");

    sf_putint(   F_Hesgc, "n2",     nx);
    sf_putfloat( F_Hesgc, "d2",     dx);
    sf_putfloat( F_Hesgc, "o2",     ox);
    sf_putstring(F_Hesgc, "label2", "x");
    sf_putstring(F_Hesgc, "unit2",  "m");

    sf_putint(   F_Hesgc, "n3",     nx0 * nz0);
    sf_putfloat( F_Hesgc, "d3",     1);
    sf_putfloat( F_Hesgc, "o3",     0);
    sf_putstring(F_Hesgc, "label3", "index");
    sf_putstring(F_Hesgc, "unit3",  "1");

    sf_putint(   F_Hesgc, "n4",     n_src);
    sf_putfloat( F_Hesgc, "d4",     1);
    sf_putfloat( F_Hesgc, "o4",     0);
    sf_putstring(F_Hesgc, "label4", "source");
    sf_putstring(F_Hesgc, "unit4",  "1");


    // The output file for the Hcg
    sf_putint(   F_Hescg, "n1",     nz);
    sf_putfloat( F_Hescg, "d1",     dz);
    sf_putfloat( F_Hescg, "o1",     oz);
    sf_putstring(F_Hescg, "label1", "z");
    sf_putstring(F_Hescg, "unit1",  "m");

    sf_putint(   F_Hescg, "n2",     nx);
    sf_putfloat( F_Hescg, "d2",     dx);
    sf_putfloat( F_Hescg, "o2",     ox);
    sf_putstring(F_Hescg, "label2", "x");
    sf_putstring(F_Hescg, "unit2",  "m");

    sf_putint(   F_Hescg, "n3",     nx0 * nz0);
    sf_putfloat( F_Hescg, "d3",     1);
    sf_putfloat( F_Hescg, "o3",     0);
    sf_putstring(F_Hescg, "label3", "index");
    sf_putstring(F_Hescg, "unit3",  "1");

    sf_putint(   F_Hescg, "n4",     n_src);
    sf_putfloat( F_Hescg, "d4",     1);
    sf_putfloat( F_Hescg, "o4",     0);
    sf_putstring(F_Hescg, "label4", "source");
    sf_putstring(F_Hescg, "unit4",  "1");


    // The output file for the Hgg
    sf_putint(   F_Hesgg, "n1",     nz);
    sf_putfloat( F_Hesgg, "d1",     dz);
    sf_putfloat( F_Hesgg, "o1",     oz);
    sf_putstring(F_Hesgg, "label1", "z");
    sf_putstring(F_Hesgg, "unit1",  "m");

    sf_putint(   F_Hesgg, "n2",     nx);
    sf_putfloat( F_Hesgg, "d2",     dx);
    sf_putfloat( F_Hesgg, "o2",     ox);
    sf_putstring(F_Hesgg, "label2", "x");
    sf_putstring(F_Hesgg, "unit2",  "m");

    sf_putint(   F_Hesgg, "n3",     nx0 * nz0);
    sf_putfloat( F_Hesgg, "d3",     1);
    sf_putfloat( F_Hesgg, "o3",     0);
    sf_putstring(F_Hesgg, "label3", "index");
    sf_putstring(F_Hesgg, "unit3",  "1");

    sf_putint(   F_Hesgg, "n4",     n_src);
    sf_putfloat( F_Hesgg, "d4",     1);
    sf_putfloat( F_Hesgg, "o4",     0);
    sf_putstring(F_Hesgg, "label4", "source");
    sf_putstring(F_Hesgg, "unit4",  "1");
}