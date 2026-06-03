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
 * @brief Unified PETGEM entry point.
 *
 * Reads the execution mode from `-mode` (forward | inversion), parses the
 * common and mode-specific parameters, resolves the PetgemMode dispatch
 * struct and runs the three lifecycle calls (setupSources, run, destroy).
 * Timers 0 and 1 are filled here; the run callback fills the rest.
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
