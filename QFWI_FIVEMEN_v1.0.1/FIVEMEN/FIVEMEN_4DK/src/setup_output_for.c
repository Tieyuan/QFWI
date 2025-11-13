/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_output_for.c: Set up the output files (forward)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_output_for()
/*< Set up the output files (forward) >*/
{
    extern bool snap;
    extern int nx, nz, nt, n_src, n_rec, nsdt, nt_snap;
    extern float dx, dz, dt, ox, oz;
    extern sf_file F_seis, F_snap;

    // The output file for the synthetic seismograms
    sf_putint(   F_seis, "n1",     n_rec);
    sf_putint(   F_seis, "d1",     1);
    sf_putint(   F_seis, "o1",     0);
    sf_putstring(F_seis, "label1", "Trace");
    sf_putstring(F_seis, "unit1",  "#");

    sf_putint(   F_seis, "n2",     nt);
    sf_putfloat( F_seis, "d2",     dt);
    sf_putfloat( F_seis, "o2",     0.);
    sf_putstring(F_seis, "label2", "Time");
    sf_putstring(F_seis, "unit2",  "s");
    
    sf_putint(   F_seis, "n3",     n_src);
    sf_putint(   F_seis, "d3",     1);
    sf_putint(   F_seis, "o3",     0);
    sf_putstring(F_seis, "label3", "Source");
    sf_putstring(F_seis, "unit3",  "#");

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

        sf_putint(   F_snap, "n4",     n_src);
        sf_putint(   F_snap, "d4",     1);
        sf_putint(   F_snap, "o4",     0);
        sf_putstring(F_snap, "label4", "Source");
        sf_putstring(F_snap, "unit4",  "#");
    }
}