/*
 * Filename: modes.c
 * Author: Octavio Castillo Reyes (UPC/BSC)
 * Date: 2026-05-13
 *
 * Description:
 * Concrete mode registry. Adding a new mode means implementing the
 * three forward.h-style entry points and wiring them in selectMode().
 */

#include <petsc.h>

#include "forward.h"
#include "modes.h"

PetscErrorCode selectMode(SimMode id, PetgemMode* out) {
  PetscFunctionBeginUser;

  switch (id) {
    case MODE_FORWARD:
      out->id           = MODE_FORWARD;
      out->setupSources = forwardSetupSources;
      out->run          = forwardRun;
      out->destroy      = forwardDestroy;
      break;

    case MODE_INVERSION:
      SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_SUP,
              "Inversion mode not yet implemented");

    default:
      SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_ARG_OUTOFRANGE,
              "Unknown execution mode: %d", (int)id);
  }

  PetscFunctionReturn(PETSC_SUCCESS);
}
