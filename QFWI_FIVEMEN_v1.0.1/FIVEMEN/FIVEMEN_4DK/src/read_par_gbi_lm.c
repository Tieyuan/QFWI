/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  read_par_gbi_lm.c: Read input parameters, input files and output files from stdin
 *                     (gradient-based waveform inversion with limied memory)
 * 
 *  Copyright (C) 2021 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 10/12/2021
--------------------------------------------------------------------------------*/
#include <rsf.h>

void read_par_gbi_lm()
/*< Read input parameters, input files and output files from stdin (gbi_lm)>*/
{
    extern bool verb, prog, upc, upg, Qcom, srt, mscale, usedmask, usegmask, domker, usePC, useP4H, usesmo, usehorf, oip, earstop, lp, useestf;
    extern int n_pml, n_th, obj, r_int, iter_max, i_opt, m_lbfgs, i_ls, nJ, geot, n_estiter;
    extern float f0, f0_m, fc, c0m_u, c0m_l, Q_u, Q_l, i_sigma_x, i_sigma_z, fcxhor, fczhor, srcestdel, srcestkap, depthsw,\
                 c_ref_src, c_ref_rec, sig_srt_ratio, r_srt_ratio, swp, swa, lspertc, lspertg, dc_tol, dg_tol, J_tol, eps1, eps2, s1PC, s2PC, estfsoff, estfloff, estecut, estlcut, estecuts, estlcuts, estfecut, estflcut, estfecuts, estflcuts;
    extern sf_file F_c0_m, F_rho, F_Q, F_src, F_rec, F_stf, F_estf, F_dat, F_dmask, F_gmask, F_PC, F_Hc, F_Hg, F_syn, F_J, F_Hdc, F_Hdg, F_c0f, F_Qf;
    extern char *bdir;

    // Read input parameters
    if (!sf_getbool( "verb",        &verb))             verb = false;           // Whether in verbose mode or not
    if (!sf_getbool( "prog",        &prog))             prog = false;           // Whether print time step progress or not
    if (!sf_getbool( "upc",         &upc))              upc = true;             // Whether update velocity or not
    if (!sf_getbool( "upg",         &upg))              upg = true;             // Whether update attenuation or not
    if (!sf_getbool( "Qcom",        &Qcom))             Qcom = false;           // Whether conduct the Q-compensation strategy
    if (!sf_getbool( "srt",         &srt))              srt = false;            // Whether conduct source region taper (SRT)
    if (!sf_getbool( "mscale",      &mscale))           mscale = false;         // Whether conduct parameter scaling
    if (!sf_getbool( "usedmask",    &usedmask))         usedmask = false;       // Whether use data masking
    if (!sf_getbool( "usegmask",    &usegmask))         usegmask = false;       // Whether use gradient masking
    if (!sf_getbool( "domker",      &domker))           domker = false;         // Whether use the dominant kernel (L0 for c, L2 for gamma)
    if (!sf_getbool( "usePC",       &usePC))            usePC = false;          // Whether to apply (multiparameter) preconditioner
    if (!sf_getbool( "useP4H",      &useP4H))           useP4H = false;         // Whether to use the multiparameter preconditioner as the inverse Hessian guess in L-BFGS
    if (!sf_getbool( "usesmo",      &usesmo))           usesmo = false;         // Whether to smooth search directions
    if (!sf_getbool( "usehorf",     &usehorf))          usehorf = false;        // Whether to use horizontal filter (k-domain low-pass)
    if (!sf_getbool( "oip",         &oip))              oip = false;            // Whether output intermediate products
    if (!sf_getbool( "earstop",     &earstop))          earstop = false;        // Whether apply early stop (objective function slope criteria)
    if (!sf_getint(  "npml",        &n_pml))            n_pml = 20;             // Thickness of the PML
    if (!sf_getint(  "nth",         &n_th))             n_th = 1;               // Number of threads per process
    if (!sf_getint(  "obj",         &obj))              obj = 1;                // Type of the objective function (1-waveform; 2-traveltime; 3-amplitude; 4-envelope; 6-normalized waveform)
    if (!sf_getint(  "rint",        &r_int))            r_int = 1;              // Interpolation rate (only used for obj=2)
    if (!sf_getint(  "iopt",        &i_opt))            i_opt = 1;              // Optimization method (1-PSD, 2-PCG_FR, 3-PCG_PR, 4-LBFGS)
    if (!sf_getint(  "mlbfgs",      &m_lbfgs))          m_lbfgs = 5;            // L-BFGS parameter (number of s/y storage)
    if (!sf_getint(  "itermax",     &iter_max))         iter_max = 10;          // Maximum iteration
    if (!sf_getint(  "ils",         &i_ls))             i_ls = 1;               // Line search method (1-coupled, 2-preferred coupled, 3-separate, 4-single scalar)
    if (!sf_getint(  "nJ",          &nJ))               nJ = 3;                 // Number of points for objective function slope estimation
    if (!sf_getfloat("f0",          &f0))               f0 = 100;               // Computing reference frequency
    if (!sf_getfloat("f0m",         &f0_m))             f0_m = 100;             // Model reference frequency
    if (!sf_getfloat("fc",          &fc))               fc = 200;               // Cut-off frequency of the low-pass filter (only used for lp=y)
    if (!sf_getfloat("c0mu",        &c0m_u))            c0m_u = 8000;           // Upper limit (roughly) of phase velocity (only used for mscale=y)
    if (!sf_getfloat("c0ml",        &c0m_l))            c0m_l = 1000;           // Lower limit (roughly) of phase velocity (only used for mscale=y)
    if (!sf_getfloat("Qu",          &Q_u))              Q_u = 1000;             // Upper limit (roughly) of Q (only used for mscale=y)
    if (!sf_getfloat("Ql",          &Q_l))              Q_l = 5;                // Lower limit (roughly) of Q (only used for mscale=y)
    if (!sf_getfloat("isigmax",     &i_sigma_x))        i_sigma_x = 2;          // Standard deviation (in grid-points) of the x-direction for smoothing (if usesmo=true)
    if (!sf_getfloat("isigmaz",     &i_sigma_z))        i_sigma_z = 2;          // Standard deviation (in grid-points) of the z-direction for smoothing (if usesmo=true)
    if (!sf_getfloat("fcxhor",      &fcxhor))           fcxhor = 1e4;           // X-direction Cut-off frequency of the horizontal low-pass filter (only used for usehorf=y)
    if (!sf_getfloat("fczhor",      &fczhor))           fczhor = 1e4;           // Z-direction Cut-off frequency of the horizontal low-pass filter (only used for usehorf=y)
    if (!sf_getfloat("crefsrc",     &c_ref_src))        c_ref_src = 3000;       // Source side reference velocity (SRT) 
    if (!sf_getfloat("crefrec",     &c_ref_rec))        c_ref_rec = 3000;       // Receiver side reference velocity (SRT)
    if (!sf_getfloat("sigsrtratio", &sig_srt_ratio))    sig_srt_ratio = .25;    // Ratio of sigma over wavelength (SRT)
    if (!sf_getfloat("rsrtratio",   &r_srt_ratio))      r_srt_ratio = 1.;       // Ratio of SRT radius over wavelength (SRT)
    if (!sf_getfloat("lspertc",     &lspertc))          lspertc = 1e-4;         // Perturbation ratio of velocity (c) for line search
    if (!sf_getfloat("lspertg",     &lspertg))          lspertg = 1e-4;         // Perturbation ratio of attenuation (gamma) for line search
    if (!sf_getfloat("dctol",       &dc_tol))           dc_tol = 1e-4;          // Minimum tolerance of velocity update
    if (!sf_getfloat("dgtol",       &dg_tol))           dg_tol = 1e-4;          // Minimum tolerance of velocity update
    if (!sf_getfloat("Jtol",        &J_tol))            J_tol = 1e-2;           // Objective function slope threshold
    if (!sf_getfloat("eps1",        &eps1))             eps1 = 1e-3;            // Propagation velocity damping factor of the inverse of the diagonal pseudo Hessian
    if (!sf_getfloat("eps2",        &eps2))             eps2 = 1e-3;            // Q damping factor of the inverse of the diagonal pseudo Hessian
    if (!sf_getfloat("s1PC",        &s1PC))             s1PC = 1.;              // Propagation velocity preconditioner weighting
    if (!sf_getfloat("s2PC",        &s2PC))             s2PC = 160.;            // Q damping factor preconditioner weighting
    if (!sf_getfloat("estfsoff",    &estfsoff))         estfsoff = 0.;        // Shortest offset for source estimation
    if (!sf_getfloat("estfloff",    &estfloff))         estfloff = 50000.;        // Longest offset for source estimation
    if (!sf_getfloat("estecuts",    &estecuts))         estecuts = 0.0;          // source estimation early stop time
    if (!sf_getfloat("estecut",     &estecut))          estecut = 0.1;          // source estimation early cutoff time
    if (!sf_getfloat("estlcut",     &estlcut))          estlcut = 9.9;          // source estimation later cutoff time
    if (!sf_getfloat("estlcuts",    &estlcuts))         estlcuts = 10.;          // source estimation later stop time
    if (!sf_getfloat("estfecuts",    &estfecuts))         estfecuts = 0.0;          // source estimation low frequency stop time
    if (!sf_getfloat("estfecut",     &estfecut))          estfecut = 0.1;          // source estimation  low frequency cutoff time
    if (!sf_getfloat("estflcut",     &estflcut))          estflcut = 9.9;          // source estimation high frequency cutoff time
    if (!sf_getfloat("estflcuts",    &estflcuts))         estflcuts = 10.;          // source estimation high frequency stop time
    if (!sf_getfloat("srcestdel",   &srcestdel))        srcestdel = 1e-3;       // source estimation filter delta
    if (!sf_getfloat("srcestkap",   &srcestkap))        srcestkap = 0.;         // source estimation filter kappa
    if (!sf_getfloat("depthsw",     &depthsw))          depthsw = 0.;           // scaling preconditioner with depth z^depthsw
    if (!sf_getbool( "useestf",     &useestf))          useestf = false;        // Whether in source estimation mode or not
    if (!sf_getint(  "geot",        &geot))             geot = 1;                // Type of the geophone (1-hydrophone; 2-vertical geophone)
    if (!sf_getint(  "nestiter",    &n_estiter))        n_estiter = 1;            // Estimate source every nestiter iterations
    if (NULL == (bdir = sf_getstring("bdir")))          bdir = "./";            // binary file directory

    // I/O files
    F_c0_m            = sf_input("c0");               // Input: Phase velocity model at frequency f0m (initial)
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
    if (usePC || useP4H) {
        F_PC          = sf_input("PC");               // Input: Multiparameter preconditioner (Pcc-Pcg-Pgc-Pgg)
    }

    if (oip) {
        F_Hc          = sf_output("Hc");              // Output: update history of c
        F_Hg          = sf_output("Hg");              // Output: update history of gamma
        F_syn         = sf_output("syn");             // Output: synthetic seismograms at each iteration
        F_J           = sf_output("J");               // Output: objective function (and step lengths) at each iteration
        F_Hdc         = sf_output("Hdc");             // Output: update direction of c at each iteration
        F_Hdg         = sf_output("Hdg");             // Output: update direction of gamma at each iteration
        F_estf         = sf_output("estf");             // Output: update direction of gamma at each iteration
    }
    F_c0f             = sf_output("c0f");             // Output: Phase velocity model at frequency f0m (final)
    F_Qf              = sf_output("Qf");              // Output: Quality factor model (final)

    // Default parameters
    lp  = false;    // Whether conduct (k domain) low-pass filter
    swp = 1.;       // Switch for the phase correction
    swa = 1.;       // Switch for the amplitude correction
    if ((!upc) && (!upg))   sf_error("At least one parameter has to be updated!\n");
}
