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


/**
 * @brief Sets up the CSEM source data required for a forward run.
 *
 * @param[in]  params  Pointer to the simulation parameters structure,
 *                      containing the source/transmitter configuration.
 * @param[out] sources Pointer to the CsemSourceSet structure to be
 *                      populated with the source data.
 *
 * @return PetscErrorCode PETSC_SUCCESS on successful execution.
 *
 * @details
 * This function is a thin wrapper around setupCsemSource() and must be
 * called once, before forwardRun(), to build the set of CSEM sources
 * (transmitters) that will be used during assembly of the right-hand
 * side of the linear system.
 *
 * @note
 * The data allocated inside `sources` (e.g. `sources->sourceArray`) must
 * be released with forwardDestroy() once the forward problem has been
 * solved.
 */
PetscErrorCode forwardSetupSources(const csemParams* params, CsemSourceSet* sources) {
  PetscFunctionBeginUser;
  PetscCall(setupCsemSource(params, sources));
  PetscFunctionReturn(PETSC_SUCCESS);
}


/**
 * @brief Executes the full forward CSEM modeling pipeline.
 *
 * @param[in]  params  Pointer to the simulation parameters structure.
 * @param[in]  sources Set of CSEM sources previously built by
 *                      forwardSetupSources(), used to assemble the
 *                      right-hand side and the left-hand side of the
 *                      linear system.
 * @param[out] timers  Array of PetscLogDouble used to record the wall-clock
 *                      time spent in each stage of the pipeline. Indices
 *                      2 to 6 are written by this function:
 *                        - timers[2]: mesh and resistivity model import.
 *                        - timers[3]: FEM context and grid setup.
 *                        - timers[4]: linear system assembly (RHS and LHS).
 *                        - timers[5]: linear system solve.
 *                        - timers[6]: post-processing (field computation).
 *
 * @return PetscErrorCode PETSC_SUCCESS on successful execution.
 *
 * @details
 * This function drives the complete forward modeling workflow for a
 * single CSEM problem:
 *
 *   1. Imports the computational mesh and the resistivity model via
 *      importGrid().
 *   2. Builds the FEM context (setupFEMContext()) and the auxiliary grid
 *      structure (setupGrid()) needed for the finite element computations.
 *   3. Assembles the right-hand side (assembleCsemRHS()) and the
 *      left-hand side, including the discrete gradient matrix `G`
 *      (assembleCsemLHS()), of the linear system.
 *   4. Solves the resulting linear system (solveCsemSystem()), producing
 *      the solution vector/matrix `X`.
 *   5. Post-processes the solution to compute the electromagnetic fields
 *      (computeFields()).
 *   6. Releases all run-local resources (mesh, resistivity vector,
 *      matrices `G`, `A`, `B`, `X`, and the FEM context).
 *
 * If `USE_EXTRAE` is defined, each stage is bracketed by Extrae events
 * (event type 1000) for performance instrumentation/tracing purposes.
 *
 * @note
 * - The `sources` argument is not modified or freed by this function; its
 *   lifetime is managed independently via forwardSetupSources() and
 *   forwardDestroy().
 * - `timers` must point to an array with at least 7 elements, since
 *   indices 0 and 1 are assumed to be reserved/used elsewhere by the
 *   caller.
 */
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

/**
 * @brief Releases the resources allocated for a CSEM source set.
 *
 * @param[in,out] sources Pointer to the CsemSourceSet structure whose
 *                         internal data will be freed.
 *
 * @return PetscErrorCode PETSC_SUCCESS on successful execution.
 *
 * @details
 * Frees the memory allocated for `sources->sourceArray` during
 * forwardSetupSources(). This function should be called once the forward
 * problem (or the full set of forward runs sharing the same sources) has
 * finished, to avoid memory leaks.
 *
 * @note
 * Only the internal `sourceArray` member is freed; the `CsemSourceSet`
 * structure itself remains the caller's responsibility.
 */
PetscErrorCode forwardDestroy(CsemSourceSet* sources) {
  PetscFunctionBeginUser;
  PetscCall(PetscFree(sources->sourceArray));
  PetscFunctionReturn(PETSC_SUCCESS);
}
