/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  read_par_fdk.c: Read input parameters, input files and output files from stdin
 *                  (finite difference Frechet kernel)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/13/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void read_par_fdk()
/*< Read input parameters, input files and output files from stdin (fdk) >*/
{
    extern bool verb, lp, prog;
    extern int n_pml, n_th, obj, r_int;
    extern float f0, f0_m, fc, fdpertc, fdpertg, swp, swa;
    extern sf_file F_c0_m, F_rho, F_Q, F_src, F_rec, F_stf, F_dat, F_Kc, F_Kg;

    // Read input parameters
    if (!sf_getbool( "verb",        &verb))             verb = false;           // Whether in verbose mode or not
    if (!sf_getbool( "prog",        &prog))             prog = false;           // Whether print time step progress or not
    if (!sf_getbool( "lp",          &lp))               lp = false;             // Whether conduct (k domain) low-pass filter
    if (!sf_getint(  "npml",        &n_pml))            n_pml = 20;             // Thickness of the PML
    if (!sf_getint(  "nth",         &n_th))             n_th = 1;               // Number of threads per process
    if (!sf_getint(  "obj",         &obj))              obj = 1;                // Type of the objective function
    if (!sf_getint(  "rint",        &r_int))            r_int = 1;              // Interpolation rate
    if (!sf_getfloat("f0",          &f0))               f0 = 100;               // Computing reference frequency
    if (!sf_getfloat("f0m",         &f0_m))             f0_m = 100;             // Model reference frequency
    if (!sf_getfloat("fc",          &fc))               fc = 200;               // Cut-off frequency of the low-pass filter (only used for lp=y)
    if (!sf_getfloat("fdpertc",     &fdpertc))          fdpertc = 1e0;          // Finite-difference perturbation (velocity)
    if (!sf_getfloat("fdpertg",     &fdpertg))          fdpertg = 1e-6;         // Finite-difference perturbation (attenuation)

    // I/O files
    F_c0_m            = sf_input("c0");               // Input: Reference phase velocity model (initial)
    F_rho             = sf_input("rho");              // Input: Density model
    F_Q               = sf_input("Q");                // Input: Quality factor model (initial)
    F_src             = sf_input("src");              // Input: Source locations
    F_rec             = sf_input("rec");              // Input: Receiver locations
    F_stf             = sf_input("stf");              // Input: Source time function
    F_dat             = sf_input("dat");              // Input: Observed data

    F_Kc              = sf_output("Kc");              // Output: c kernel
    F_Kg              = sf_output("Kg");              // Output: gamma kernel

    // Default parameters
    swp = 1.;       // Switch for the phase correction
    swa = 1.;       // Switch for the amplitude correction
}