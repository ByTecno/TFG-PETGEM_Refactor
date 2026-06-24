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


/**
 * @brief Resolves a simulation mode identifier to its concrete implementation.
 *
 * @param[in]  id  Identifier of the execution mode to select (e.g.
 *                 MODE_FORWARD, MODE_INVERSION).
 * @param[out] out Pointer to the PetgemMode structure to be populated with
 *                  the `id` field and the corresponding `setupSources`,
 *                  `run`, and `destroy` function pointers.
 *
 * @return PetscErrorCode PETSC_SUCCESS on successful execution.
 *
 * @details
 * This function acts as the mode registry for the PETGEM solver: given a
 * `SimMode` value, it wires `out` with the function pointers that
 * implement the forward.h-style entry points (`setupSources`, `run`,
 * `destroy`) for that mode.
 *
 * Currently only `MODE_FORWARD` is implemented, mapping to
 * forwardSetupSources(), forwardRun(), and forwardDestroy(). Adding
 * support for a new mode requires implementing its three entry points
 * and adding a corresponding `case` here.
 *
 * @note
 * - `MODE_INVERSION` is recognized but not yet implemented; selecting it
 *   triggers a PETSC_ERR_SUP error.
 * - Any other value of `id` results in a PETSC_ERR_ARG_OUTOFRANGE error.
 */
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
