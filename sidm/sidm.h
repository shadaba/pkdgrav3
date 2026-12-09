/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): Monte Carlo elastic scattering.
 *
 *  PKDGRAV3 is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 */
#ifndef SIDM_SIDM_H
#define SIDM_SIDM_H

#include "pkd.h"
#include "smooth/smoothfcn.h"

/*
** Kernel convention (same as SMX_DENSITY): fBall is the distance to the
** nSIDMNeighbors-th neighbour and is the support radius 2h of the M4 cubic spline,
**   W(r,h) = 1/(pi h^3) * { 1 - 1.5 q^2 + 0.75 q^3   (q < 1)
**                           0.25 (2-q)^3           (1 <= q < 2) },  q = r/h.
**
** SMX_SIDM_DENSITY (asymmetric, active dark matter particles only) stores
**   ball()          = fBall (= 2h)
**   density()       = sum_j m_j W(r_ij, h)
**   sidm().fSigV    = 1D velocity dispersion: sqrt( <|v_j - <v>|^2>_W / 3 ),
**                     with kernel-and-mass weighted averages over the neighbours
**                     (the particle itself included). Raw code-unit velocities.
*/
void sidmDensity(particleStore::ParticleReference& p, float fBall, int nSmooth, NN* nnList, SMF* smf);
using SmoothHelperSIDMDensity = SmoothHelperAsymmetric;

/* Cubic spline M4 kernel W(r,h), normalised in 3D; r2 = r^2, ih = 1/h. */
static inline double sidmKernelW(double r2, double ih) {
    const double q2 = r2 * ih * ih;
    double w;
    if (q2 < 1.0) {
        const double q = sqrt(q2);
        w = 1.0 - 1.5 * q2 + 0.75 * q2 * q;
    }
    else if (q2 < 4.0) {
        const double t = 2.0 - sqrt(q2);
        w = 0.25 * t * t * t;
    }
    else w = 0.0;
    return w * M_1_PI * ih * ih * ih;
}

#endif
