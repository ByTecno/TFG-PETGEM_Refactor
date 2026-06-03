/*
  Filename: test_inputs.c
  Author: Ángel Jiménez Torres

  Description:
  Unit tests for readCsemParams, which reads and validates simulation
  parameters from the PETSc options database. The tests inject options
  programmatically with PetscOptionsSetValue, call readCsemParams, and check
  both the happy path (all fields populated) and the validation rules (nord
  range, missing mandatory option).
*/

#include "inputs.h"
#include "petgem_test.h"

/* Inject all mandatory forward-mode options into the global options database. */
static PetscErrorCode setMandatoryOptions(void) {
  PetscFunctionBeginUser;
  PetscCall(PetscOptionsSetValue(NULL, "-nord", "2"));
  PetscCall(PetscOptionsSetValue(NULL, "-mesh_filename", "mesh.h5"));
  PetscCall(PetscOptionsSetValue(NULL, "-receivers_filename", "receivers.h5"));
  PetscCall(PetscOptionsSetValue(NULL, "-source_filename", "sources.txt"));
  PetscCall(PetscOptionsSetValue(NULL, "-output_dir", "out"));
  PetscCall(PetscOptionsSetValue(NULL, "-output_filename", "responses"));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Remove every option this test suite may have set, so tests stay independent. */
static PetscErrorCode clearAllOptions(void) {
  PetscFunctionBeginUser;
  PetscCall(PetscOptionsClearValue(NULL, "-nord"));
  PetscCall(PetscOptionsClearValue(NULL, "-mesh_filename"));
  PetscCall(PetscOptionsClearValue(NULL, "-receivers_filename"));
  PetscCall(PetscOptionsClearValue(NULL, "-source_filename"));
  PetscCall(PetscOptionsClearValue(NULL, "-output_dir"));
  PetscCall(PetscOptionsClearValue(NULL, "-output_filename"));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* All mandatory options present: every field must be populated correctly. */
static PetscErrorCode test_readCsemParams_happyPath(void) {
  PetscFunctionBeginUser;
  PetscCall(setMandatoryOptions());

  csemParams params;
  params.mode = MODE_FORWARD;
  PetscCall(readCsemParams(&params));

  ASSERT_INT_EQ(params.common.nord, 2);
  ASSERT_INT_EQ(params.common.numMPITasks, 1); /* run serially */

  PetscBool eq;
  PetscCall(PetscStrcmp(params.common.meshFile, "mesh.h5", &eq));
  ASSERT_TRUE(eq, "meshFile parsed");
  PetscCall(PetscStrcmp(params.common.receiversFile, "receivers.h5", &eq));
  ASSERT_TRUE(eq, "receiversFile parsed");
  PetscCall(PetscStrcmp(params.common.sourceFilename, "sources.txt", &eq));
  ASSERT_TRUE(eq, "sourceFilename parsed");
  PetscCall(PetscStrcmp(params.common.outputDirectory, "out", &eq));
  ASSERT_TRUE(eq, "outputDirectory parsed");
  PetscCall(PetscStrcmp(params.common.outputFilename, "responses", &eq));
  ASSERT_TRUE(eq, "outputFilename parsed");

  PetscCall(clearAllOptions());
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* nord outside [1,3] must be rejected. */
static PetscErrorCode test_readCsemParams_nordOutOfRange(void) {
  PetscFunctionBeginUser;
  PetscCall(setMandatoryOptions());
  PetscCall(PetscOptionsSetValue(NULL, "-nord", "5")); /* invalid */

  csemParams params;
  params.mode = MODE_FORWARD;

  PetscPushErrorHandler(petgemSilentErrorHandler, NULL);
  PetscErrorCode ierr = readCsemParams(&params);
  PetscPopErrorHandler();

  ASSERT_TRUE(ierr != PETSC_SUCCESS, "nord=5 should be rejected");

  PetscCall(clearAllOptions());
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* A missing mandatory option (mesh filename) must be rejected. */
static PetscErrorCode test_readCsemParams_missingMandatory(void) {
  PetscFunctionBeginUser;
  PetscCall(setMandatoryOptions());
  PetscCall(PetscOptionsClearValue(NULL, "-mesh_filename")); /* drop a mandatory one */

  csemParams params;
  params.mode = MODE_FORWARD;

  PetscPushErrorHandler(petgemSilentErrorHandler, NULL);
  PetscErrorCode ierr = readCsemParams(&params);
  PetscPopErrorHandler();

  ASSERT_TRUE(ierr != PETSC_SUCCESS, "missing mesh_filename should be rejected");

  PetscCall(clearAllOptions());
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char** argv) {
  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));

  PetscPrintf(PETSC_COMM_WORLD, "Running inputs unit tests...\n\n");

  RUN_TEST(test_readCsemParams_happyPath);
  RUN_TEST(test_readCsemParams_nordOutOfRange);
  RUN_TEST(test_readCsemParams_missingMandatory);

  TEST_SUMMARY();

  PetscInt failures = petgemTestFailures;
  PetscCall(PetscFinalize());
  return failures != 0 ? 1 : 0;
}
