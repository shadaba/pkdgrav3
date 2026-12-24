/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  SIDM: first proposal of a sub-step by kNN over its active particles (SMX_SIDM_PROPOSE_GATHER), see sidm_knn.cxx.
 *
 *  PKDGRAV3 is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 */
#ifndef SIDM_SIDM_KNN_H
#define SIDM_SIDM_KNN_H
#include <cstdint>
#include "smooth/smooth.h"

uint64_t sidmProposeKnn(SMX smx, SMF* smf);

#endif
