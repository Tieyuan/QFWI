/*--------------------------------------------------------------------------------
 *  FractIonal Viscoacoustic wavEforM invErsioN (Fivemen)
 * 
 *  inside_model_rec.c: Determine if a receiver is within the model domain
 * 
 *  Copyright (C) 2020 The Pennsylvania State University
 *  Unauthorized copying of this file, via any medium is strictly prohibited
 *  Proprietary and confidential
 * 
 *  Author: Guangchi Xing <joshuashiing.psu@gmail.com>
 *  Last update: 12/08/2020
--------------------------------------------------------------------------------*/
#include <rsf.h>
#include <fd.h>

bool inside_model_rec(int i_rec)
/*< Determine if a receiver is within the model domain >*/
{
    /*----------------------------------------------------------------------------
     *  Input
     *      i_rec: receiver index
     *  Output
     *      w:  true (inside model) | false (outside model)
    ----------------------------------------------------------------------------*/
    extern int *ix_rec, *iz_rec;

    bool inside;

    inside = inside_model(ix_rec[i_rec], iz_rec[i_rec]);
    return inside;
}