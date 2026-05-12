/*
 * Filename: forward.c
 * Author: Octavio Castillo Reyes (UPC/BSC)
 * Date: 2026-05-13
 *
 * Description:
 * Implementation of the forward CSEM mode. The full pipeline (grid
 * import, FEM context setup, linear-system assembly, solve and
 * post-processing) lives in forwardRun. Sources are set up by
 * forwardSetupSources before run; forwardDestroy releases source data.
 */

#include <petsc.h>
#include <petscdmplex.h>
#include <petscsys.h>

#include "assembly.h"
#include "forward.h"
#include "grid.h"
#include "hvfem.h"
#include "postprocessing.h"
#include "solver.h"
#include "transmitter.h"

#ifdef USE_EXTRAE
#include "extrae_user_events.h"
#endif

PetscErrorCode forwardSetupSources(const csemParams* params, CsemSourceSet* sources) {
  PetscFunctionBeginUser;
  PetscCall(setupCsemSource(params, sources));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode forwardRun(const csemParams* params, const CsemSourceSet sources, PetscLogDouble* timers) {
  PetscFunctionBeginUser;

  DM dm;
  Vec resistivity;
  Mat A, B, X;
  Mat G = NULL;
  FEMContext fem;
  Grid grid;
  PetscLogDouble start_timer, end_timer;

/* Import mesh and resistivity model */
#ifdef USE_EXTRAE
  Extrae_event(1000, 5);
#endif

  PetscCall(PetscTime(&start_timer));
  PetscCall(importGrid(params, &dm, &resistivity));
  PetscCall(PetscTime(&end_timer));
  timers[2] = end_timer - start_timer;

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

/* Setup grid for FE computations */
#ifdef USE_EXTRAE
  Extrae_event(1000, 6);
#endif

  PetscCall(PetscTime(&start_timer));
  PetscCall(setupFEMContext(params, dm, &fem));
  PetscCall(setupGrid(params, &dm, &grid));
  PetscCall(PetscTime(&end_timer));
  timers[3] = end_timer - start_timer;

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

/* Setup linear system */
#ifdef USE_EXTRAE
  Extrae_event(1000, 7);
#endif

  PetscCall(PetscTime(&start_timer));
  PetscCall(assembleCsemRHS(params, sources, dm, &fem, &B));
  PetscCall(assembleCsemLHS(params, sources, dm, grid, &fem, resistivity, &A, &G));
  PetscCall(PetscTime(&end_timer));
  timers[4] = end_timer - start_timer;

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

/* Solve linear system */
#ifdef USE_EXTRAE
  Extrae_event(1000, 8);
#endif

  PetscCall(PetscTime(&start_timer));
  PetscCall(solveCsemSystem(params, dm, A, B, G, &X));
  PetscCall(PetscTime(&end_timer));
  timers[5] = end_timer - start_timer;

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

/* Postprocessing solution */
#ifdef USE_EXTRAE
  Extrae_event(1000, 9);
#endif

  PetscCall(PetscTime(&start_timer));
  PetscCall(computeFields(params, sources, dm, &fem, X));
  PetscCall(PetscTime(&end_timer));
  timers[6] = end_timer - start_timer;

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

  /* Release run-local resources */
  PetscCall(DMDestroy(&dm));
  PetscCall(VecDestroy(&resistivity));
  PetscCall(MatDestroy(&G));
  PetscCall(MatDestroy(&A));
  PetscCall(MatDestroy(&B));
  PetscCall(MatDestroy(&X));
  PetscCall(destroyFEMContext(&fem));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode forwardDestroy(CsemSourceSet* sources) {
  PetscFunctionBeginUser;
  PetscCall(PetscFree(sources->sourceArray));
  PetscFunctionReturn(PETSC_SUCCESS);
}
