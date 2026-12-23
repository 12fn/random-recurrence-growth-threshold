// Rigorous two-sided bounds: L <= lambda(beta) <= R for all beta in [bl,bh] (any h gives valid bounds; h from solve.hpp makes them good).
#pragma once
#include "solve.hpp"
static inline bool enclose(Solver&s,double bl,double bh,double&L,double&R){ fault=false; Drift V(s.t,s.h); L=R=0; if(!V.mesh_ok()||!V.bound(1,bl,bh)) return false; R=V.correct(300,-1e9); if(!V.bound(-1,bl,bh)) return false; L=-V.correct(300,-1e9); return true; }
