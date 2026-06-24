/*
 * Filename: petgem.c
 * Author: Octavio Castillo Reyes (UPC/BSC)
 * Date: 2026-05-13
 *
 * Description:
 * PETGEM main entry point. Handles the --version flag, initializes
 * PETSc/MPI, parses common and mode-specific parameters, resolves the
 * execution mode via selectMode(), and drives its lifecycle
 * (setupSources, run, destroy). Also prints the header/footer banners
 * and the per-stage timing report.
 */


static char help[] = "PETGEM kernel for 3D CSEM modeling and inversion using high-order vector finite elements.\n\
  Command line usage:\n\
    mpirun -n <np> ./petgem -mode {forward,inversion} -options_file <file.txt>\n";

/* C libraries */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* PETSc functions */
#include <petsc.h>
#include <petscsys.h>

/* PETGEM functions */
#include "common.h"
#include "inputs.h"
#include "modes.h"
#include "transmitter.h"
#include "version.h"

#ifdef USE_EXTRAE
#include "extrae_user_events.h"
#endif

/**
 * @brief Unified PETGEM entry point for forward and inversion CSEM modeling.
 *
 * @param[in] argc Number of command-line arguments.
 * @param[in] argv Array of command-line argument strings. Supports a
 *                  `--version` flag (handled before PETSc initialization)
 *                  and PETSc-style options such as `-mode {forward,inversion}`
 *                  and `-options_file <file.txt>`.
 *
 * @return int 0 on successful execution.
 *
 * @details
 * This function is the single entry point for the PETGEM kernel and drives
 * the full execution lifecycle regardless of the selected mode:
 *
 *   1. Handles `--version` as a special case, printing the PETGEM version
 *      and exiting before any PETSc/MPI initialization takes place.
 *   2. Initializes PETSc/MPI (PetscInitialize()) and retrieves the
 *      communicator size and rank.
 *   3. Prints the PETGEM header (printHeader()).
 *   4. Reads the execution mode from the `-mode` option (defaulting to
 *      `forward` if not provided) and parses the common and mode-specific
 *      simulation parameters via readCsemParams().
 *   5. Resolves the concrete mode implementation through selectMode(),
 *      obtaining the `PetgemMode` dispatch struct with its
 *      `setupSources`, `run`, and `destroy` function pointers.
 *   6. Invokes the three lifecycle calls of the selected mode, in order:
 *      `setupSources` to build the CSEM source set, `run` to execute the
 *      full forward/inversion pipeline, and `destroy` to release the
 *      source data.
 *   7. Prints the elapsed-time report (printTimers()) and the PETGEM
 *      footer (printFooter()).
 *   8. Finalizes PETSc (PetscFinalize()).
 *
 * Timing instrumentation: `timers[0]` measures parameter parsing
 * (readCsemParams()) and `timers[1]` measures source setup
 * (`mode_impl.setupSources`); both are filled here. The remaining
 * entries, `timers[2]` through `timers[6]`, are filled by the mode's
 * `run` callback (see forwardRun() for the forward mode) and cover mesh
 * import, FEM/grid setup, assembly, solve, and post-processing,
 * respectively.
 *
 * If `USE_EXTRAE` is defined, the main stages (initialization, header,
 * parameter parsing, source setup, footer) are bracketed by Extrae events
 * (event type 1000) for performance instrumentation/tracing purposes.
 *
 * @note
 * - The `--version` path bypasses PETSc initialization entirely and does
 *   not call PetscFinalize().
 * - `sources` is zero-initialized before use and is only valid between
 *   the `setupSources` and `destroy` calls of the selected mode.
 * - Errors from any PETSc/PETGEM call (e.g. unsupported or unknown mode)
 *   are propagated via PetscCall() and abort execution with the
 *   corresponding PETSc error code.
 */
int main(int argc, char** argv) {

  /* Check if the --version option is provided */
  if (argc > 1 && strcmp(argv[1], "--version") == 0) {
    printf("PETGEM version %d.%d.%d\n", VERSION_MAJOR, VERSION_MINOR, VERSION_PATCH);
    return 0;
  }

  /* Variables declaration */
  PetscMPIInt rank, size;
  csemParams params;
  CsemSourceSet sources = {0};
  PetgemMode mode_impl;
  PetscLogDouble timers[7] = {0};
  PetscLogDouble start_timer, end_timer;
  PetscBool flg;
  PetscEnum mode_idx = (PetscEnum)MODE_FORWARD;
  const char* const modeNames[] = {"forward", "inversion", "SimMode", "MODE_", NULL};

  /* PETSC initialization */
  PetscFunctionBeginUser;
#ifdef USE_EXTRAE
  Extrae_event(1000, 1);
#endif

  PetscCall(PetscInitialize(&argc, &argv, (char*)0, help));
  PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &size));
  PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

/* Print PETGEM header */
#ifdef USE_EXTRAE
  Extrae_event(1000, 2);
#endif

  PetscCall(printHeader());

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

/* Parse user parameters */
#ifdef USE_EXTRAE
  Extrae_event(1000, 3);
#endif

  /* Read execution mode (default: forward) */
  PetscCall(PetscOptionsGetEnum(NULL, NULL, "-mode", modeNames, &mode_idx, &flg));
  params.mode = (SimMode)mode_idx;

  /* Read common + mode-specific parameters */
  PetscCall(PetscTime(&start_timer));
  PetscCall(readCsemParams(&params));
  PetscCall(PetscTime(&end_timer));
  timers[0] = end_timer - start_timer;

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

  /* Resolve mode implementation */
  PetscCall(selectMode(params.mode, &mode_impl));

/* Create and setup sources via mode dispatch */
#ifdef USE_EXTRAE
  Extrae_event(1000, 4);
#endif

  PetscCall(PetscTime(&start_timer));
  PetscCall(mode_impl.setupSources(&params, &sources));
  PetscCall(PetscTime(&end_timer));
  timers[1] = end_timer - start_timer;

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

  /* Run the mode pipeline (fills timers[2..6]) */
  PetscCall(mode_impl.run(&params, sources, timers));

  /* Print timers */
  PetscCall(printTimers(timers));

/* Print PETGEM footer */
#ifdef USE_EXTRAE
  Extrae_event(1000, 10);
#endif

  PetscCall(printFooter());

#ifdef USE_EXTRAE
  Extrae_event(1000, 0);
#endif

  /* Mode cleanup */
  PetscCall(mode_impl.destroy(&sources));

  /* PETSc finalize */
  PetscCall(PetscFinalize());
  return 0;
}
