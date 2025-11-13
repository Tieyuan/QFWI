/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_output_ker.c: Set up the output files (Frechet kernels)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/02/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_output_ker()
/*< Set up the output files (Frechet kernels) >*/
{
    extern bool snap;
    extern int nx, nz, nt_snap, nsdt, n_src;
    extern float dx, dz, dt, ox, oz;
    extern sf_file F_Kc, F_Kg, F_snap;

    // The output file for the velocity (c) kernel
    sf_putint(   F_Kc, "n1",     nz);
    sf_putfloat( F_Kc, "d1",     dz);
    sf_putfloat( F_Kc, "o1",     oz);
    sf_putstring(F_Kc, "label1", "z");
    sf_putstring(F_Kc, "unit1",  "m");

    sf_putint(   F_Kc, "n2",     nx);
    sf_putfloat( F_Kc, "d2",     dx);
    sf_putfloat( F_Kc, "o2",     ox);
    sf_putstring(F_Kc, "label2", "x");
    sf_putstring(F_Kc, "unit2",  "m");

    // The output file for the attenuation (gamma) kernel
    sf_putint(   F_Kg, "n1",     nz);
    sf_putfloat( F_Kg, "d1",     dz);
    sf_putfloat( F_Kg, "o1",     oz);
    sf_putstring(F_Kg, "label1", "z");
    sf_putstring(F_Kg, "unit1",  "m");

    sf_putint(   F_Kg, "n2",     nx);
    sf_putfloat( F_Kg, "d2",     dx);
    sf_putfloat( F_Kg, "o2",     ox);
    sf_putstring(F_Kg, "label2", "x");
    sf_putstring(F_Kg, "unit2",  "m");

    // The output file for the snapshots
    if (snap) {
        sf_putint(   F_snap, "n1",     nz);
        sf_putfloat( F_snap, "d1",     dz);
        sf_putfloat( F_snap, "o1",     oz);
        sf_putstring(F_snap, "label1", "z");
        sf_putstring(F_snap, "unit1",  "m");

        sf_putint(   F_snap, "n2",     nx);
        sf_putfloat( F_snap, "d2",     dx);
        sf_putfloat( F_snap, "o2",     ox);
        sf_putstring(F_snap, "label2", "x");
        sf_putstring(F_snap, "unit2",  "m");

        sf_putint(   F_snap, "n3",     nt_snap);
        sf_putfloat( F_snap, "d3",     dt * nsdt);
        sf_putfloat( F_snap, "o3",     0.);
        sf_putstring(F_snap, "label3", "Time");
        sf_putstring(F_snap, "unit3",  "s");

        sf_putint(   F_snap, "n4",     4);
        sf_putfloat( F_snap, "d4",     1);
        sf_putfloat( F_snap, "o4",     0.);
        sf_putstring(F_snap, "label4", "Wavefield");
        sf_putstring(F_snap, "unit4",  "#");

        sf_putint(   F_snap, "n5",     n_src);
        sf_putint(   F_snap, "d5",     1);
        sf_putint(   F_snap, "o5",     0);
        sf_putstring(F_snap, "label5", "Source");
        sf_putstring(F_snap, "unit5",  "#");
    }
}