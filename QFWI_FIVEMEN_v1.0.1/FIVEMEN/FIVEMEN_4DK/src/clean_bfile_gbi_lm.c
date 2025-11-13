/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  clean_bfile_gbi_lm.c: Remove binary files for gradient-based inversion (limited memory)
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/29/2020
--------------------------------------------------------------------------------*/

#include <stdio.h>

void clean_bfile_gbi_lm()
/*< Remove binary files for gradient-based inversion (limited memory) >*/
{
    extern int n_src, pid;
    extern char *bdir;
    char F_dLdcp[100], F_dLdgp[100];
    int i_src;

    if (pid != 0)   return;                                 // Only operate on the Process 0

    for (i_src = 0; i_src < n_src; i_src++) {
        sprintf(F_dLdcp, "%s/dLdcp_%.4d.bin", bdir, i_src);  // binary file to store dL / dc p
        sprintf(F_dLdgp, "%s/dLdgp_%.4d.bin", bdir, i_src);  // binary file to store dL / dg p
        remove(F_dLdcp);
        remove(F_dLdgp);
    }
}