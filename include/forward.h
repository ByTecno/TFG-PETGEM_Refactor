/*
  Filename: forward.h
  Author: Octavio Castillo Reyes (UPC/BSC)
  Date: 2026-05-13

  Description:
  Public interface for the forward CSEM mode. Provides the three
  entry points (setupSources, run, destroy) wired into PetgemMode by
  selectMode().
*/

#ifndef FORWARD_H
#define FORWARD_H

#include "inputs.h"
#include "transmitter.h"
#include <petsc.h>

PetscErrorCode forwardSetupSources(const csemParams* params, CsemSourceSet* sources);

PetscErrorCode forwardRun(const csemParams* params, const CsemSourceSet sources, PetscLogDouble* timers);

PetscErrorCode forwardDestroy(CsemSourceSet* sources);

#endif
