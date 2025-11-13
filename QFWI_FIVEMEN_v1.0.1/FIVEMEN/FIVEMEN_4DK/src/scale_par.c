/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  scale_par.c: Scale media parameters
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 05/13/2020
--------------------------------------------------------------------------------*/

#include <rsf.h>

void scale_par()
/*< Scale media parameters >*/
{
    /*----------------------------------------------------------------------------
     *  m' = (m - m_d) / m_a    Parameter scaled to [-1, 1] (not rigorous)
     * 
     *  m_a = (m_u + m_l) / 2   Average
     *  m_d = (m_u - m_l) / 2   Deviation (half-range)
     * 
     *  Interaction coefficients:
     *  d / dm' = (d / dm) * (dm / dm')
     *          = (d / dm) * m_d
     *  d^2 / dm1' dm2' = d^2 / dm1 dm2 * m1_d * m2_d
     * 
     *  Model parameter difference (delta_m):
     *  nu'  = nu / m_d
    ----------------------------------------------------------------------------*/

    extern bool mscale;
    extern float c0m_u, c0m_l, Q_u, Q_l, f0, f0_m, c_a, c_d, g_a, g_d;
    float c_u, c_l, g_u, g_l;

    if (mscale) {   // Conduct parameter scaling

        // Average and deviation of gamma
        g_u = atan(1 / Q_l) / SF_PI;
        g_l = atan(1 / Q_u) / SF_PI;
        g_a = (g_u + g_l) / 2;
        g_d = (g_u - g_l);

        // Average and deviation of c
        c_u = c0m_u * pow((f0 / f0_m), g_a) * cos(SF_PI * g_a / 2);
        c_l = c0m_l * pow((f0 / f0_m), g_a) * cos(SF_PI * g_a / 2);
        c_a = (c_u + c_l) / 2;
        c_d = (c_u - c_l);
        
    } else {        // Not conduct parameter scaling
        c_a = 0.;
        c_d = 1.;
        g_a = 0.;
        g_d = 1.;
    }
}
