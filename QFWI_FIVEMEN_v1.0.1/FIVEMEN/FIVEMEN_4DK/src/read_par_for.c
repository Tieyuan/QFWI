/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  read_par_for.c: Read input parameters, input files and output files from stdin
 *                  (forward modeling)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/13/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>

void read_par_for()
/*< Read input parameters, input files and output files from stdin (for) >*/
{
    extern bool verb, snap, lp, prog;
    extern int n_pml, n_th, nsdt, nt, geot;
    extern float f0, f0_m, dt, t_max, swp, swa, fc;
    extern sf_file F_c0_m, F_rho, F_Q, F_src, F_rec, F_stf, F_seis, F_snap;

    // Read input parameters
    if (!sf_getbool( "verb",    &verb))     verb = false;           // Whether in verbose mode or not
    if (!sf_getbool( "prog",    &prog))     prog = false;           // Whether print time step progress or not
    if (!sf_getbool( "snap",    &snap))     snap = false;           // Whether output snapshots or not
    if (!sf_getbool( "lp",      &lp))       lp = false;             // Whether conduct (k domain) low-pass filter
    if (!sf_getint(  "npml",    &n_pml))    n_pml = 20;             // Thickness of the PML
    if (!sf_getint(  "nth",     &n_th))     n_th = 1;               // Number of threads per process
    if (!sf_getint(  "nsdt",    &nsdt))     nsdt = 1;               // Time sampling rate for wavefield snapshots (only used for snap=y)
    if (!sf_getfloat("f0",      &f0))       f0 = 100;               // Computing reference frequency
    if (!sf_getfloat("f0m",     &f0_m))     f0_m = 100;             // Model reference frequency
    if (!sf_getfloat("fc",      &fc))       fc = 200;               // Cut-off frequency of the low-pass filter (only used for lp=y)
    if (!sf_getfloat("dt",      &dt))       dt = 1e-4;              // Time step
    if (!sf_getfloat("tmax",    &t_max))    t_max = 1.;             // Max simulation time
    if (!sf_getfloat("swp",     &swp))      swp = 1.;               // Switch for the phase correction
    if (!sf_getfloat("swa",     &swa))      swa = 1.;               // Switch for the amplitude correction
    if (!sf_getint(  "geot",        &geot))             geot = 1;                // Type of the geophone (1-hydrophone; 2-vertical geophone)

    nt = round(t_max / dt) + 1;                                     // Number of time steps
    
    // I/O files
    F_c0_m            = sf_input("c0");               // Input: Reference phase velocity model
    F_rho             = sf_input("rho");              // Input: Density model
    F_Q               = sf_input("Q");                // Input: Quality factor model
    F_src             = sf_input("src");              // Input: Source locations
    F_rec             = sf_input("rec");              // Input: Receiver locations
    F_stf             = sf_input("stf");              // Input: Source time function
    
    F_seis            = sf_output("fseis");           // Output: Seismograms at receivers
    if (snap)  F_snap = sf_output("fsnap");           // Output: Wavefield snapshots
}
