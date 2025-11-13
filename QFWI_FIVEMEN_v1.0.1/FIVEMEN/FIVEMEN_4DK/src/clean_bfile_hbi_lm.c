/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  clean_bfile_hbi_lm.c: Remove binary files for Hessian-based inversion (limited memory)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/29/2020
--------------------------------------------------------------------------------*/

#include <stdio.h>

void clean_bfile_hbi_lm()
/*< Remove binary files for Hessian-based inversion (limited memory) >*/
{
    extern int n_src, pid;
    extern char *bdir;
    char F_dLdcp[100], F_dLdgp[100], F_dLdcaq[100], F_dLdgaq[100], F_d2Ldc2p[100], F_d2Ldcdgp[100], F_d2Ldg2p[100], F_mu2[100];
    int i_src;

    if (pid != 0)   return;                                         // Only operate on the Process 0

    for (i_src = 0; i_src < n_src; i_src++) {
        sprintf(F_dLdcp,    "%s/dLdcp_%.4d.bin",    bdir, i_src);    // binary file to store dL/dc p
        sprintf(F_dLdgp,    "%s/dLdgp_%.4d.bin",    bdir, i_src);    // binary file to store dL/dg p
        sprintf(F_dLdcaq,   "%s/dLdcaq_%.4d.bin",   bdir, i_src);    // binary file to store (dL/dc)* q
        sprintf(F_dLdgaq,   "%s/dLdgaq_%.4d.bin",   bdir, i_src);    // binary file to store (dL/dg)* q
        sprintf(F_d2Ldc2p,  "%s/d2Ldc2p_%.4d.bin",  bdir, i_src);    // binary file to store d^2L/dc^2 p
        sprintf(F_d2Ldcdgp, "%s/d2Ldcdgp_%.4d.bin", bdir, i_src);    // binary file to store d^2L/dcdg p
        sprintf(F_d2Ldg2p,  "%s/d2Ldg2p_%.4d.bin",  bdir, i_src);    // binary file to store d^2L/dg^2 p
        sprintf(F_mu2,      "%s/mu2_%.4d.bin",      bdir, i_src);    // binary file to store mu2

        remove(F_dLdcp);
        remove(F_dLdgp);
        remove(F_dLdcaq);
        remove(F_dLdgaq);
        remove(F_d2Ldc2p);
        remove(F_d2Ldcdgp);
        remove(F_d2Ldg2p);
        remove(F_mu2);
    }
}