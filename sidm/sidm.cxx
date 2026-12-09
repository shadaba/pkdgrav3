/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): Monte Carlo elastic scattering.
 *
 *  PKDGRAV3 is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 */
#ifdef HAVE_CONFIG_H
    #include "config.h"
#else
    #include "pkd_config.h"
#endif
#include <cmath>
#include "sidm/sidm.h"

using blitz::TinyVector;

void sidmDensity(particleStore::ParticleReference& P, float fBall, int nSmooth, NN* nnList, SMF* smf) {
    PKD pkd = smf->pkd;
    const double ih = 2.0 / fBall; // fBall = 2h
    double rho = 0.0, wsum = 0.0;
    TinyVector<double, 3> vsum(0.0);
    double v2sum = 0.0;
    for (int i = 0; i < nSmooth; ++i) {
        auto Q = pkd->particles[nnList[i].pPart];
        const double mw = Q.mass() * sidmKernelW(nnList[i].fDist2, ih);
        if (mw <= 0.0) continue;
        TinyVector<double, 3> v = Q.velocity();
        rho += mw;
        wsum += mw;
        vsum += mw * v;
        v2sum += mw * dot(v, v);
    }
    P.set_ball(fBall);
    P.set_density(rho);
    double sig2 = 0.0;
    if (wsum > 0.0) {
        TinyVector<double, 3> vmean = vsum / wsum;
        sig2 = v2sum / wsum - dot(vmean, vmean);
        if (sig2 < 0.0) sig2 = 0.0;
    }
    P.sidm().fSigV = sqrt(sig2 / 3.0);
}
