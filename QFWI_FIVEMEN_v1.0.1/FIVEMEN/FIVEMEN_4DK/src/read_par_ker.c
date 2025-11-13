/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  read_par_ker.c: Read input parameters, input files and output files from stdin
 *                  (Frechet kernel)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 01/22/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>

void read_par_ker()
/*< Read input parameters, input files and output files from stdin (ker) >*/
{
    extern bool verb, prog, Qcom, srt, mscale, usedmask, usegmask, domker, usesmo, lp, snap;
    extern int n_pml, n_th, obj, r_int, nsdt;
    extern float f0, f0_m, fc, c0m_u, c0m_l, Q_u, Q_l, i_sigma_x, i_sigma_z, c_ref_src, c_ref_rec, sig_srt_ratio, r_srt_ratio, swp, swa;
    extern sf_file F_c0_m, F_rho, F_Q, F_src, F_rec, F_stf, F_dat, F_dmask, F_gmask, F_Kc, F_Kg, F_snap;

    // Read input parameters
    if (!sf_getbool( "verb",        &verb))             verb = false;           // Whether in verbose mode or not
    if (!sf_getbool( "prog",        &prog))             prog = false;           // Whether print time step progress or not
    if (!sf_getbool( "Qcom",        &Qcom))             Qcom = false;           // Whether conduct the Q-compensation strategy
    if (!sf_getbool( "srt",         &srt))              srt = false;            // Whether conduct source region taper (SRT)
    if (!sf_getbool( "mscale",      &mscale))           mscale = false;         // Whether conduct parameter scaling
    if (!sf_getbool( "usedmask",    &usedmask))         usedmask = false;       // Whether use data masking
    if (!sf_getbool( "usegmask",    &usegmask))         usegmask = false;       // Whether use gradient masking
    if (!sf_getbool( "domker",      &domker))           domker = false;         // Whether use the dominant kernel (L0 for c, L2 for gamma)
    if (!sf_getbool( "usesmo",      &usesmo))           usesmo = false;         // Whether to smooth search directions
    if (!sf_getbool( "snap",        &snap))             snap = false;           // Whether output snapshots or not
    if (!sf_getint(  "npml",        &n_pml))            n_pml = 20;             // Thickness of the PML
    if (!sf_getint(  "nth",         &n_th))             n_th = 1;               // Number of threads per process
    if (!sf_getint(  "obj",         &obj))              obj = 1;                // Type of the objective function (1-waveform; 2-traveltime; 3-amplitude; 4-envelope)
    if (!sf_getint(  "rint",        &r_int))            r_int = 1;              // Interpolation rate (only used for obj=2)
    if (!sf_getint(  "nsdt",        &nsdt))             nsdt = 1;               // Time sampling rate for wavefield snapshots (only used for snap=y)
    if (!sf_getfloat("f0",          &f0))               f0 = 100;               // Computing reference frequency
    if (!sf_getfloat("f0m",         &f0_m))             f0_m = 100;             // Model reference frequency
    if (!sf_getfloat("fc",          &fc))               fc = 200;               // Cut-off frequency of the low-pass filter (only used for lp=y)
    if (!sf_getfloat("c0mu",        &c0m_u))            c0m_u = 8000;           // Upper limit (roughly) of phase velocity (only used for mscale=y)
    if (!sf_getfloat("c0ml",        &c0m_l))            c0m_l = 1000;           // Lower limit (roughly) of phase velocity (only used for mscale=y)
    if (!sf_getfloat("Qu",          &Q_u))              Q_u = 1000;             // Upper limit (roughly) of Q (only used for mscale=y)
    if (!sf_getfloat("Ql",          &Q_l))              Q_l = 5;                // Lower limit (roughly) of Q (only used for mscale=y)
    if (!sf_getfloat("isigmax",     &i_sigma_x))        i_sigma_x = 2;          // standard deviation (in grid-points) of the x-direction for smoothing (if usesmo=true)
    if (!sf_getfloat("isigmaz",     &i_sigma_z))        i_sigma_z = 2;          // standard deviation (in grid-points) of the z-direction for smoothing (if usesmo=true)
    if (!sf_getfloat("crefsrc",     &c_ref_src))        c_ref_src = 3000;       // Source side reference velocity (SRT) 
    if (!sf_getfloat("crefrec",     &c_ref_rec))        c_ref_rec = 3000;       // Receiver side reference velocity (SRT)
    if (!sf_getfloat("sigsrtratio", &sig_srt_ratio))    sig_srt_ratio = .25;    // Ratio of sigma over wavelength (SRT)
    if (!sf_getfloat("rsrtratio",   &r_srt_ratio))      r_srt_ratio = 1.;       // Ratio of SRT radius over wavelength (SRT)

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

    F_Kc              = sf_output("Kc");              // Output: c kernel
    F_Kg              = sf_output("Kg");              // Output: gamma kernel
    if (snap) {
        F_snap        = sf_output("fsnap");           // Output: Wavefield snapshots
    }

    // Default parameters
    lp  = false;    // Whether conduct (k domain) low-pass filter
    swp = 1.;       // Switch for the phase correction
    swa = 1.;       // Switch for the amplitude correction
}