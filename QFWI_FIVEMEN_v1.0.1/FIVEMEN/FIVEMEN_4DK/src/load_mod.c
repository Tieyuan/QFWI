/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  load_mod.c: Load models from files and setup the PML
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 04/05/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

void load_mod()
/*< Load models from files and setup the PML >*/
{
    extern int nx0, nz0, nx, nz, n_pml;
    extern float dx, dz, ox0, oz0, ox, oz, f0, f0_m, c_max, dt;
    extern float *pml_x, *pml_z, *pml_x_sgx, *pml_z_sgz;
    extern float **rho, **rho_sgx, **rho_sgz, **rho_sgx_inv, **rho_sgz_inv, **gam, **c;
    extern float ***beta;
    extern sf_file F_c0_m, F_rho, F_Q;
    extern const float PML_ALPHA;
    float **c0_m_in, **Q_in, **rho_in, **c0_m, **Q;
    sf_axis ax0, az0;
    
    // Read the model axes and setup the grid with PML sponges
    az0 = sf_iaxa(F_c0_m, 1); nz0 = sf_n(az0); dz = sf_d(az0); oz0 = sf_o(az0);
    ax0 = sf_iaxa(F_c0_m, 2); nx0 = sf_n(ax0); dx = sf_d(ax0); ox0 = sf_o(ax0);
    nx = nx0 + 2 * n_pml;
    nz = nz0 + 2 * n_pml;
    ox = ox0 - dx * n_pml;
    oz = oz0 - dz * n_pml;

    // Read from files the models of phase velocity, Q value and density
    c0_m_in  = sf_floatalloc2(nz0, nx0);
    Q_in     = sf_floatalloc2(nz0, nx0);
    rho_in   = sf_floatalloc2(nz0, nx0);
    sf_floatread(c0_m_in[0], nz0 * nx0, F_c0_m);
    sf_floatread(Q_in[0],    nz0 * nx0, F_Q);
    sf_floatread(rho_in[0],  nz0 * nx0, F_rho);

    // Add PML sponge
    c0_m = sf_floatalloc2(nz, nx);
    Q    = sf_floatalloc2(nz, nx);
    rho  = sf_floatalloc2(nz, nx);
    add_sponge(nx0, nz0, n_pml, c0_m_in, c0_m);
    // GXTEST
    add_sponge(nx0, nz0, n_pml, Q_in,    Q);
    // add_inf_sponge(nx0, nz0, n_pml, Q_in, Q);
    // GXTEST
    add_sponge(nx0, nz0, n_pml, rho_in,  rho);

    // Setup density (and inverse density on the staggered grid)
    rho_sgx     = sf_floatalloc2(nz, nx);
    rho_sgz     = sf_floatalloc2(nz, nx);
    rho_sgx_inv = sf_floatalloc2(nz, nx);
    rho_sgz_inv = sf_floatalloc2(nz, nx);
    setup_density(nx, nz, rho, rho_sgx, rho_sgz, rho_sgx_inv, rho_sgz_inv);

    // Setup the Kjartansson model parameters (c and gamma)
    c     = sf_floatalloc2(nz, nx);
    gam   = sf_floatalloc2(nz, nx);
    setup_kjar(nx, nz, f0, f0_m, c0_m, Q, &c_max, c, gam);

    // Setup the fractional viscoacoustic wave equation parameters (beta)
    beta = sf_floatalloc3(5, nz, nx);
    setup_visco(nx, nz, f0, c, gam, beta);

    // Setup the PML coefficients
    pml_x     = sf_floatalloc(nx);
    pml_z     = sf_floatalloc(nz);
    pml_x_sgx = sf_floatalloc(nx);
    pml_z_sgz = sf_floatalloc(nz);
    setup_pml(false, nx, n_pml, dx, dt, PML_ALPHA, c_max, pml_x);
    setup_pml(false, nz, n_pml, dz, dt, PML_ALPHA, c_max, pml_z);
    setup_pml(true,  nx, n_pml, dx, dt, PML_ALPHA, c_max, pml_x_sgx);
    setup_pml(true,  nz, n_pml, dz, dt, PML_ALPHA, c_max, pml_z_sgz);

    // Free variables
    free(c0_m_in); free(Q_in); free(rho_in);
    free(c0_m); free(Q);
}