/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  read_par_Hes.c: Read input parameters, input files and output files from stdin
 *                  (explicit Hessian matrix computation)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/11/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>

void read_par_Hes()
/*< Read input parameters, input files and output files from stdin (fdk) >*/
{
    extern bool verb, prog, srt, mscale, usedmask, gnh, lp;
    extern int n_pml, n_th, obj;
    extern float f0, f0_m, fc, c0m_u, c0m_l, Q_u, Q_l, c_ref_src, c_ref_rec, sig_srt_ratio, r_srt_ratio, nuc_Hes, nug_Hes, swp, swa;
    extern sf_file F_c0_m, F_rho, F_Q, F_src, F_rec, F_stf, F_dat, F_dmask, F_Hescc, F_Hesgc, F_Hescg, F_Hesgg;

    // Read input parameters
    if (!sf_getbool( "verb",        &verb))             verb = false;           // Whether in verbose mode or not
    if (!sf_getbool( "prog",        &prog))             prog = false;           // Whether print time step progress or not
    if (!sf_getbool( "srt",         &srt))              srt = false;            // Whether conduct source region taper (SRT)
    if (!sf_getbool( "mscale",      &mscale))           mscale = false;         // Whether conduct parameter scaling
    if (!sf_getbool( "usedmask",    &usedmask))         usedmask = false;       // Whether use data masking
    if (!sf_getbool( "gnh",         &gnh))              gnh = false;            // Whether to apply the Gauss-Newton approximation
    if (!sf_getint(  "npml",        &n_pml))            n_pml = 20;             // Thickness of the PML
    if (!sf_getint(  "nth",         &n_th))             n_th = 1;               // Number of threads per process
    if (!sf_getfloat("f0",          &f0))               f0 = 100;               // Computing reference frequency
    if (!sf_getfloat("f0m",         &f0_m))             f0_m = 100;             // Model reference frequency
    if (!sf_getfloat("fc",          &fc))               fc = 200;               // Cut-off frequency of the low-pass filter (only used for lp=y)
    if (!sf_getfloat("c0mu",        &c0m_u))            c0m_u = 8000;           // Upper limit (roughly) of phase velocity (only used for mscale=y)
    if (!sf_getfloat("c0ml",        &c0m_l))            c0m_l = 1000;           // Lower limit (roughly) of phase velocity (only used for mscale=y)
    if (!sf_getfloat("Qu",          &Q_u))              Q_u = 1000;             // Upper limit (roughly) of Q (only used for mscale=y)
    if (!sf_getfloat("Ql",          &Q_l))              Q_l = 5;                // Lower limit (roughly) of Q (only used for mscale=y)
    if (!sf_getfloat("crefsrc",     &c_ref_src))        c_ref_src = 3000;       // Source side reference velocity (SRT) 
    if (!sf_getfloat("crefrec",     &c_ref_rec))        c_ref_rec = 3000;       // Receiver side reference velocity (SRT)
    if (!sf_getfloat("sigsrtratio", &sig_srt_ratio))    sig_srt_ratio = .25;    // Ratio of sigma over wavelength (SRT)
    if (!sf_getfloat("rsrtratio",   &r_srt_ratio))      r_srt_ratio = 1.;       // Ratio of SRT radius over wavelength (SRT)
    if (!sf_getfloat("nucHes",      &nuc_Hes))          nuc_Hes = 1.;           // Velocity scatterer for the Hessian matrix computation
    if (!sf_getfloat("nugHes",      &nug_Hes))          nug_Hes = 1.;           // Attenuation scatterer for the Hessian matrix computation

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

    F_Hescc           = sf_output("Hescc");           // Output: c part of the Hessian matrix with velocity scatterer
    F_Hesgc           = sf_output("Hesgc");           // Output: gamma part of the Hessian matrix with velocity scatterer
    F_Hescg           = sf_output("Hescg");           // Output: c part of the Hessian matrix with attenuation scatterer
    F_Hesgg           = sf_output("Hesgg");           // Output: gamma part of the Hessian matrix with attenuation scatterer

    // Default parameters
    lp  = false;    // Whether conduct (k domain) low-pass filter
    obj = 1;        // Only compute for the waveform objective function
    swp = 1.;       // Switch for the phase correction
    swa = 1.;       // Switch for the amplitude correction
}