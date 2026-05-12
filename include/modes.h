/*
  Filename: modes.h
  Author: Octavio Castillo Reyes (UPC/BSC)
  Date: 2026-05-13

  Description:
  Factory interface for execution modes. PetgemMode bundles the three
  entry points each mode must provide (setupSources, run, destroy);
  selectMode resolves a SimMode id to the concrete implementation.
  main() consumes this struct so the top-level flow is mode-agnostic.
*/

#ifndef MODES_H
#define MODES_H

#include "inputs.h"
#include "transmitter.h"
#include <petsc.h>

typedef struct {
  SimMode id;
  PetscErrorCode (*setupSources)(const csemParams* params, CsemSourceSet* sources);
  PetscErrorCode (*run)(const csemParams* params, const CsemSourceSet sources, PetscLogDouble* timers);
  PetscErrorCode (*destroy)(CsemSourceSet* sources);
} PetgemMode;

PetscErrorCode selectMode(SimMode id, PetgemMode* out);

#endif
