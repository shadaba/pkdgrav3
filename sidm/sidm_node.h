/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  SIDM: bucket-wise first proposal of a sub-step (SMX_SIDM_PROPOSE_GATHER), see sidm_node.cxx.
 */
#ifndef SIDM_SIDM_NODE_H
#define SIDM_SIDM_NODE_H
#include <cstdint>
#include "smooth/smooth.h"

uint64_t sidmProposeNodes(SMX smx, SMF* smf);

#endif
