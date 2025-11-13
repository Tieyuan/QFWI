/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  setup_output_hbi.c: Set up the output files (Hessian-based waveform inversion)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/14/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void setup_output_hbi()
/*< Set up the output files (Hessian-based waveform inversion) >*/
{
    extern bool oip;
    extern int nx, nz, n_src, n_rec, nt, iter_max, il_max, nx0, nz0, nt_stf;
    extern float dx, dz, dt, ox, oz, ox0, oz0;
    extern sf_file F_Hc, F_Hg, F_syn, F_J, F_HKc, F_HKg, F_deltac, F_deltag, F_Hdc, F_Hdg, F_c0f, F_Qf, F_estf;

    if (oip) {
        // The output file for the update history of velocity (c)
        sf_putint(   F_Hc, "n1",     nz);
        sf_putfloat( F_Hc, "d1",     dz);
        sf_putfloat( F_Hc, "o1",     oz);
        sf_putstring(F_Hc, "label1", "z");
        sf_putstring(F_Hc, "unit1",  "m");

        sf_putint(   F_Hc, "n2",     nx);
        sf_putfloat( F_Hc, "d2",     dx);
        sf_putfloat( F_Hc, "o2",     ox);
        sf_putstring(F_Hc, "label2", "x");
        sf_putstring(F_Hc, "unit2",  "m");

        sf_putint(   F_Hc, "n3",     iter_max + 1);
        sf_putint(   F_Hc, "d3",     1);
        sf_putint(   F_Hc, "o3",     0);
        sf_putstring(F_Hc, "label3", "Iteration");
        sf_putstring(F_Hc, "unit3",  "#");

        // The output file for the update history of attenuation (gamma)
        sf_putint(   F_Hg, "n1",     nz);
        sf_putfloat( F_Hg, "d1",     dz);
        sf_putfloat( F_Hg, "o1",     oz);
        sf_putstring(F_Hg, "label1", "z");
        sf_putstring(F_Hg, "unit1",  "m");

        sf_putint(   F_Hg, "n2",     nx);
        sf_putfloat( F_Hg, "d2",     dx);
        sf_putfloat( F_Hg, "o2",     ox);
        sf_putstring(F_Hg, "label2", "x");
        sf_putstring(F_Hg, "unit2",  "m");

        sf_putint(   F_Hg, "n3",     iter_max + 1);
        sf_putint(   F_Hg, "d3",     1);
        sf_putint(   F_Hg, "o3",     0);
        sf_putstring(F_Hg, "label3", "Iteration");
        sf_putstring(F_Hg, "unit3",  "#");

        // The output file for the synthetic seismograms at each iteration
        sf_putint(   F_syn, "n1",     n_rec);
        sf_putint(   F_syn, "d1",     1);
        sf_putint(   F_syn, "o1",     0);
        sf_putstring(F_syn, "label1", "Trace");
        sf_putstring(F_syn, "unit1",  "#");

        sf_putint(   F_syn, "n2",     nt);
        sf_putfloat( F_syn, "d2",     dt);
        sf_putfloat( F_syn, "o2",     0.);
        sf_putstring(F_syn, "label2", "Time");
        sf_putstring(F_syn, "unit2",  "s");
        
        sf_putint(   F_syn, "n3",     n_src);
        sf_putint(   F_syn, "d3",     1);
        sf_putint(   F_syn, "o3",     0);
        sf_putstring(F_syn, "label3", "Source");
        sf_putstring(F_syn, "unit3",  "#");

        sf_putint(   F_syn, "n4",     iter_max);
        sf_putint(   F_syn, "d4",     1);
        sf_putint(   F_syn, "o4",     0);
        sf_putstring(F_syn, "label4", "Iteration");
        sf_putstring(F_syn, "unit4",  "#");

        // The output file for the objective function (and step lengths) at each iteration
        sf_putint(   F_J, "n1",     3);
        sf_putint(   F_J, "d1",     1);
        sf_putint(   F_J, "o1",     0);
        sf_putstring(F_J, "label1", "Status");
        sf_putstring(F_J, "unit1",  "#");

        sf_putint(   F_J, "n2",     iter_max);
        sf_putint(   F_J, "d2",     1);
        sf_putint(   F_J, "o2",     0);
        sf_putstring(F_J, "label2", "Iteration");
        sf_putstring(F_J, "unit2",  "#");

        // The output file for the velocity (c) gradient at each iteration
        sf_putint(   F_HKc, "n1",     nz);
        sf_putfloat( F_HKc, "d1",     dz);
        sf_putfloat( F_HKc, "o1",     oz);
        sf_putstring(F_HKc, "label1", "z");
        sf_putstring(F_HKc, "unit1",  "m");

        sf_putint(   F_HKc, "n2",     nx);
        sf_putfloat( F_HKc, "d2",     dx);
        sf_putfloat( F_HKc, "o2",     ox);
        sf_putstring(F_HKc, "label2", "x");
        sf_putstring(F_HKc, "unit2",  "m");

        sf_putint(   F_HKc, "n3",     iter_max);
        sf_putint(   F_HKc, "d3",     1);
        sf_putint(   F_HKc, "o3",     0);
        sf_putstring(F_HKc, "label3", "Iteration");
        sf_putstring(F_HKc, "unit3",  "#");

        // The output file for the attenuation (gamma) gradient at each iteration
        sf_putint(   F_HKg, "n1",     nz);
        sf_putfloat( F_HKg, "d1",     dz);
        sf_putfloat( F_HKg, "o1",     oz);
        sf_putstring(F_HKg, "label1", "z");
        sf_putstring(F_HKg, "unit1",  "m");

        sf_putint(   F_HKg, "n2",     nx);
        sf_putfloat( F_HKg, "d2",     dx);
        sf_putfloat( F_HKg, "o2",     ox);
        sf_putstring(F_HKg, "label2", "x");
        sf_putstring(F_HKg, "unit2",  "m");

        sf_putint(   F_HKg, "n3",     iter_max);
        sf_putint(   F_HKg, "d3",     1);
        sf_putint(   F_HKg, "o3",     0);
        sf_putstring(F_HKg, "label3", "Iteration");
        sf_putstring(F_HKg, "unit3",  "#");

        // The output file for the velocity (c) gradient at each iteration
        sf_putint(   F_deltac, "n1",     nz);
        sf_putfloat( F_deltac, "d1",     dz);
        sf_putfloat( F_deltac, "o1",     oz);
        sf_putstring(F_deltac, "label1", "z");
        sf_putstring(F_deltac, "unit1",  "m");

        sf_putint(   F_deltac, "n2",     nx);
        sf_putfloat( F_deltac, "d2",     dx);
        sf_putfloat( F_deltac, "o2",     ox);
        sf_putstring(F_deltac, "label2", "x");
        sf_putstring(F_deltac, "unit2",  "m");

        sf_putint(   F_deltac, "n3",     iter_max * il_max);
        sf_putint(   F_deltac, "d3",     1);
        sf_putint(   F_deltac, "o3",     0);
        sf_putstring(F_deltac, "label3", "ILiter");
        sf_putstring(F_deltac, "unit3",  "#");

        // The output file for the attenuation (g) gradient at each iteration
        sf_putint(   F_deltag, "n1",     nz);
        sf_putfloat( F_deltag, "d1",     dz);
        sf_putfloat( F_deltag, "o1",     oz);
        sf_putstring(F_deltag, "label1", "z");
        sf_putstring(F_deltag, "unit1",  "m");

        sf_putint(   F_deltag, "n2",     nx);
        sf_putfloat( F_deltag, "d2",     dx);
        sf_putfloat( F_deltag, "o2",     ox);
        sf_putstring(F_deltag, "label2", "x");
        sf_putstring(F_deltag, "unit2",  "m");

        sf_putint(   F_deltag, "n3",     iter_max * il_max);
        sf_putint(   F_deltag, "d3",     1);
        sf_putint(   F_deltag, "o3",     0);
        sf_putstring(F_deltag, "label3", "ILiter");
        sf_putstring(F_deltag, "unit3",  "#");

        // The output file for the update direction of velocity (c) at each iteration
        sf_putint(   F_Hdc, "n1",     nz);
        sf_putfloat( F_Hdc, "d1",     dz);
        sf_putfloat( F_Hdc, "o1",     oz);
        sf_putstring(F_Hdc, "label1", "z");
        sf_putstring(F_Hdc, "unit1",  "m");

        sf_putint(   F_Hdc, "n2",     nx);
        sf_putfloat( F_Hdc, "d2",     dx);
        sf_putfloat( F_Hdc, "o2",     ox);
        sf_putstring(F_Hdc, "label2", "x");
        sf_putstring(F_Hdc, "unit2",  "m");

        sf_putint(   F_Hdc, "n3",     iter_max);
        sf_putint(   F_Hdc, "d3",     1);
        sf_putint(   F_Hdc, "o3",     0);
        sf_putstring(F_Hdc, "label3", "Iteration");
        sf_putstring(F_Hdc, "unit3",  "#");

        // The output file for the update direction of attenuation (gamma) at each iteration
        sf_putint(   F_Hdg, "n1",     nz);
        sf_putfloat( F_Hdg, "d1",     dz);
        sf_putfloat( F_Hdg, "o1",     oz);
        sf_putstring(F_Hdg, "label1", "z");
        sf_putstring(F_Hdg, "unit1",  "m");

        sf_putint(   F_Hdg, "n2",     nx);
        sf_putfloat( F_Hdg, "d2",     dx);
        sf_putfloat( F_Hdg, "o2",     ox);
        sf_putstring(F_Hdg, "label2", "x");
        sf_putstring(F_Hdg, "unit2",  "m");

        sf_putint(   F_Hdg, "n3",     iter_max);
        sf_putint(   F_Hdg, "d3",     1);
        sf_putint(   F_Hdg, "o3",     0);
        sf_putstring(F_Hdg, "label3", "Iteration");
        sf_putstring(F_Hdg, "unit3",  "#");

        // The output file for the estimated stf at each iteration
        sf_putint(   F_estf, "n1",     nt_stf);
        sf_putfloat(   F_estf, "d1",     dt);
        sf_putfloat(   F_estf, "o1",     0.);
        sf_putstring(F_estf, "label1", "Time");
        sf_putstring(F_estf, "unit1",  "s");

        sf_putint(   F_estf, "n2",     n_src);
        sf_putint( F_estf, "d2",     1);
        sf_putint( F_estf, "o2",     0);
        sf_putstring(F_estf, "label2", "Source");
        sf_putstring(F_estf, "unit2",  "#");
        
        sf_putint(   F_estf, "n3",     iter_max);
        sf_putint(   F_estf, "d3",     1);
        sf_putint(   F_estf, "o3",     0);
        sf_putstring(F_estf, "label3", "Iteration");
        sf_putstring(F_estf, "unit3",  "#");
    }

    // The output file for the final phase velocity model
    sf_putint(   F_c0f, "n1",     nz0);
    sf_putfloat( F_c0f, "d1",     dz);
    sf_putfloat( F_c0f, "o1",     oz0);
    sf_putstring(F_c0f, "label1", "z");
    sf_putstring(F_c0f, "unit1",  "m");

    sf_putint(   F_c0f, "n2",     nx0);
    sf_putfloat( F_c0f, "d2",     dx);
    sf_putfloat( F_c0f, "o2",     ox0);
    sf_putstring(F_c0f, "label2", "x");
    sf_putstring(F_c0f, "unit2",  "m");

    // The output file for the final quality factor model
    sf_putint(   F_Qf, "n1",     nz0);
    sf_putfloat( F_Qf, "d1",     dz);
    sf_putfloat( F_Qf, "o1",     oz0);
    sf_putstring(F_Qf, "label1", "z");
    sf_putstring(F_Qf, "unit1",  "m");

    sf_putint(   F_Qf, "n2",     nx0);
    sf_putfloat( F_Qf, "d2",     dx);
    sf_putfloat( F_Qf, "o2",     ox0);
    sf_putstring(F_Qf, "label2", "x");
    sf_putstring(F_Qf, "unit2",  "m");
}
