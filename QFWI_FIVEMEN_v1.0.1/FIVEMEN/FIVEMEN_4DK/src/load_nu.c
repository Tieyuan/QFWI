/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_nu.c: Load the model space vector and setup the PML
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 09/06/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void load_nu()
/*< Load the model space vector and setup the PML >*/
{
    /*-------------------------------------------------------------------------------
    *  Note: The model space vector nu we load here is 
    *        actually the nu' after the parameter scaling
    *     
    *  nu = nu' * m_d
    -------------------------------------------------------------------------------*/

    extern int nx0, nz0, nx, nz, n_pml;
    extern float **nuc, **nug;
    extern sf_file F_nuc, F_nug;

    float **nuc_in, **nug_in;

    // Read nu (both c and gamma parts) from input files
    nuc_in = sf_floatalloc2(nz0, nx0);
    nug_in = sf_floatalloc2(nz0, nx0);
    sf_floatread(nuc_in[0], nz0 * nx0, F_nuc);
    sf_floatread(nug_in[0], nz0 * nx0, F_nug);

    // Add PML sponge
    nuc = sf_floatalloc2(nz, nx);
    nug = sf_floatalloc2(nz, nx);
    add_blank_sponge(nx0, nz0, n_pml, nuc_in, nuc);
    add_blank_sponge(nx0, nz0, n_pml, nug_in, nug);

    // Free variables
    free(nuc_in);
    free(nug_in);
}