/*  This file is part of PKDGRAV3 (http://www.pkdgrav.org/).
 *  Self-interacting dark matter (SIDM): the particles of one SIDM sub-step, per thread.
 *
 *  PKDGRAV3 is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 */
#ifndef SIDM_SIDM_WORK_H
#define SIDM_SIDM_WORK_H
#include <algorithm>
#include <cstdint>
#include <vector>

/*
** A sub-step involves its active particles (SIDM_FLAG_DUE) and their neighbours; the passes visit only
** these, so the cost of a sub-step follows its active particles, not the particles on the thread.
**
** Between SIDM sub-steps no particle holds sub-step state: uKey = SIDM_NO_KEY, uLastKey = 0, and none of
** SIDM_FLAG_DUE, _PROPOSER, _DONE, _SCATTERED (uFlags keeps SIDM_KEEP only). Within a sub-step only particles in
** marked blocks (16 consecutive local indices) hold it: the PREPARE service marks the blocks of the
** active particles, and a pass that writes sub-step state into another particle of its own thread, or
** combines it into one, marks that particle's block. The resets of the passes and the FINISH service at
** the end of the sub-step visit the marked blocks only. PREPARE clears every particle at the first
** sub-step of the run and at each top step (rung 0), where all particles are active anyway.
*/
/*
** What only an active particle needs, and only during its sub-step, is kept here beside due[] rather than in every
** particle (the particles are moved whole by tree builds and domain decompositions, and read by gravity): slot j
** belongs to the particle due[j]. The loops over due[] set iSlot = j before they call a pass on the particle.
*/
struct sidmWork {
    static constexpr int nBlockBits = 4;
    std::vector<std::int32_t> due;       // local indices of the active particles, ascending
    std::vector<std::int32_t> dueBucket; // for each bucket with active particles: the first of them in due[]
    std::vector<float> dueBall;          // per slot: gather radius of the later rounds (kNN radius of the first proposal)
    std::vector<float> dueElapsed;       // per slot: SIDM step of this sub-step (dtGrav / q), in units of dDelta
    std::vector<std::uint16_t> dueOpen;  // per slot: open candidates it proposed this round (minus the one it executed)
    std::int32_t iSlot = -1;             // slot of the particle a pass is working on
    std::vector<std::uint8_t> marked;    // per block of local indices: 1 if marked
    std::vector<std::uint32_t> blocks;   // the marked blocks
    std::uint64_t nScatterSum = 0;       // sum of nScatter over this thread's particles at the last full scan + 2 per scatter done here
    float fPmax = 0.0f;                  // largest P_ij evaluated by this thread's proposers since the proposal pass began
    bool bInit = false;                  // a full scan has established the state above

    void clear_due() {
        due.clear();
        dueBucket.clear();
        dueBall.clear();
        dueElapsed.clear();
        dueOpen.clear();
        iSlot = -1;
    }
    /* After clear_due() and the clearing of blocks: give their memory back if the lists can hold more than nKeep
    ** particles. The start-of-run rates pass lists every particle (14 B each in due[] and the slots, 0.25 B in
    ** blocks); clear() keeps the capacity, so without this that memory stayed allocated for the whole run. */
    void release_if_over(std::size_t nKeep) {
        if (due.capacity() <= nKeep) return;
        std::vector<std::int32_t>().swap(due);
        std::vector<std::int32_t>().swap(dueBucket);
        std::vector<float>().swap(dueBall);
        std::vector<float>().swap(dueElapsed);
        std::vector<std::uint16_t>().swap(dueOpen);
        std::vector<std::uint32_t>().swap(blocks);
    }
    void add_due(std::int32_t i, float fElapsed) {
        due.push_back(i);
        dueBall.push_back(0.0f);
        dueElapsed.push_back(fElapsed);
        dueOpen.push_back(0);
    }
    void mark(std::int32_t i) {
        const std::uint32_t b = std::uint32_t(i) >> nBlockBits;
        if (b >= marked.size()) marked.resize(b + 1, 0);
        if (!marked[b]) {
            marked[b] = 1;
            blocks.push_back(b);
        }
    }
    /* f(i) for every local index i in the marked blocks (nLocal: number of local particles) */
    template <class F>
    void for_marked(std::int32_t nLocal, F&& f) const {
        for (auto b : blocks) {
            const std::int32_t i0 = std::int32_t(b << nBlockBits);
            const std::int32_t i1 = std::min<std::int32_t>(nLocal, i0 + (1 << nBlockBits));
            for (std::int32_t i = i0; i < i1; ++i) f(i);
        }
    }
};
#endif
