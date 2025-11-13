/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  read_par_rtm.c: Read input parameters, input files and output files from stdin
 *                  (Reverse-time migration)
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 08/20/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>

void read_par_rtm()
/*< Read input parameters, input files and output files from stdin (ker) >*/
{
    extern bool verb, prog, Qcom, usedmask, usegmask, mscale, lp;
    extern int n_pml, n_th, obj, geot;
    extern float f0, f0_m, fc, swp, swa;
    extern sf_file F_c0_m, F_rho, F_Q, F_src, F_rec, F_stf, F_dat, F_dmask, F_gmask, F_img;

    // Read input parameters
    if (!sf_getbool( "verb",        &verb))             verb = false;           // Whether in verbose mode or not
    if (!sf_getbool( "prog",        &prog))             prog = false;           // Whether print time step progress or not
    if (!sf_getbool( "Qcom",        &Qcom))             Qcom = false;           // Whether conduct the Q-compensation strategy
    if (!sf_getbool( "usedmask",    &usedmask))         usedmask = false;       // Whether use data masking
    if (!sf_getbool( "usegmask",    &usegmask))         usegmask = false;       // Whether use gradient masking
    if (!sf_getint(  "npml",        &n_pml))            n_pml = 20;             // Thickness of the PML
    if (!sf_getint(  "nth",         &n_th))             n_th = 1;               // Number of threads per process
    if (!sf_getfloat("f0",          &f0))               f0 = 100;               // Computing reference frequency
    if (!sf_getfloat("f0m",         &f0_m))             f0_m = 100;             // Model reference frequency
    if (!sf_getfloat("fc",          &fc))               fc = 200;               // Cut-off frequency of the low-pass filter (only used for lp=y)

    // I/O files
    F_c0_m            = sf_input("c0");               // Input: Reference phase velocity model (initial)
    F_rho             = sf_input("rho");              // Input: Density model
    F_Q               = sf_input("Q");                // Input: Quality factor model (initial)
    F_src             = sf_input("src");              // Input: Source locations
    F_rec             = sf_input("rec");              // Input: Receiver locations
    F_stf             = sf_input("stf");              // Input: Source time function
    F_dat             = sf_input("dat");              // Input: Observed data
    if (usedmask) {
        F_dmask       = sf_input("dmask");            // Input: Data mask
    }
    if (usegmask) {
        F_gmask       = sf_input("gmask");            // Input: Gradient mask
    }

    F_img             = sf_output("img");             // output: migration image

    // Default parameters
    mscale = false; // Whether conduct parameter scaling
    lp  = false;    // Whether conduct (k domain) low-pass filter
    swp = 1.;       // Switch for the phase correction
    swa = 1.;       // Switch for the amplitude correction
    obj = 5;        // RTM objective function (adjoint source = data)
    geot = 1;        // RTM receiver type
}
