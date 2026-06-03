/*
  Filename: test_e2e.c
  Author: Ángel Jiménez Torres

  Description:
  End-to-end integration test for the full forward CSEM pipeline. Drives the
  same sequence of calls that fm_csem.c performs in production —
  readCsemParams, setupCsemSource, importGrid, setupFEMContext, setupGrid,
  assembleCsemRHS / assembleCsemLHS, solveCsemSystem, computeFields —
  against the reference model under tests/csem_model/.

  Pipeline stages are exposed as independent sub-tests, each linked through a
  shared static struct. If stage N fails, the [FAIL] is attributed to that
  stage and the downstream stages are reported as [SKIP] so the operator sees
  exactly where the regression is, without a cascade of unrelated failures.
*/

#include "assembly.h"
#include "common.h"
#include "grid.h"
#include "hvfem.h"
#include "inputs.h"
#include "petgem_test.h"
#include "postprocessing.h"
#include "solver.h"
#include "transmitter.h"

/* Reference configuration file shipped with the project. It points
   readCsemParams at tests/csem_model/{model_p1.h5, receivers.h5, sources.txt}
   and sets the solver options (BDDC/FGMRES, nord=1). */
#define E2E_OPTIONS_FILE "tests/csem_model/params_nord1.txt"

/* Output directory for the e2e run. Overrides the value in the options file
   so the test data folder is not polluted. */
#define E2E_OUTPUT_DIR "/tmp/petgem_e2e_out"
#define E2E_OUTPUT_FILENAME "responses_e2e"

/* Shared state across pipeline stages. Stage flags let later sub-tests
   detect that a prerequisite did not complete and emit [SKIP] instead of
   compounding the original failure. */
static struct {
  PetscBool     paramsOk;
  PetscBool     sourcesOk;
  PetscBool     gridOk;
  PetscBool     femOk;
  PetscBool     assemblyOk;
  PetscBool     solverOk;
  csemParams    params;
  CsemSourceSet sources;
  DM            dm;
  Vec           resistivity;
  FEMContext    fem;
  Grid          grid;
  Mat           A;
  Mat           B;
  Mat           X;
  Mat           G;
} pipeline;

/* Stage 1: load the production options file and parse it via readCsemParams.
   The output directory is overridden so the artifacts land under /tmp. */
static PetscErrorCode test_e2e_step1_readParams(void) {
  PetscFunctionBeginUser;

  PetscCall(PetscOptionsInsertFile(PETSC_COMM_WORLD, NULL, E2E_OPTIONS_FILE, PETSC_TRUE));
  PetscCall(PetscOptionsSetValue(NULL, "-output_dir", E2E_OUTPUT_DIR));
  PetscCall(PetscOptionsSetValue(NULL, "-output_filename", E2E_OUTPUT_FILENAME));
  PetscCall(createDirectory(E2E_OUTPUT_DIR));

  pipeline.params.mode = MODE_FORWARD;
  PetscCall(readCsemParams(&pipeline.params));

  ASSERT_INT_EQ(pipeline.params.common.nord, 1);
  ASSERT_TRUE(pipeline.params.common.meshFile[0] != '\0', "meshFile populated");

  pipeline.paramsOk = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Stage 2: parse the CSEM source file referenced by the parameters. */
static PetscErrorCode test_e2e_step2_setupSources(void) {
  PetscFunctionBeginUser;
  if (!pipeline.paramsOk) TEST_SKIP("step1 (readParams) did not complete");

  PetscCall(setupCsemSource(&pipeline.params, &pipeline.sources));
  ASSERT_TRUE(pipeline.sources.numSources > 0, "at least one source expected");
  ASSERT_TRUE(pipeline.sources.freq > 0.0, "source frequency must be positive");

  pipeline.sourcesOk = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Stage 3: read the HDF5 mesh + resistivity into a DMPlex / Vec. */
static PetscErrorCode test_e2e_step3_importGrid(void) {
  PetscFunctionBeginUser;
  if (!pipeline.paramsOk) TEST_SKIP("step1 (readParams) did not complete");

  PetscCall(importGrid(&pipeline.params, &pipeline.dm, &pipeline.resistivity));
  ASSERT_TRUE(pipeline.dm != NULL, "importGrid must produce a DM");
  ASSERT_TRUE(pipeline.resistivity != NULL, "importGrid must produce a resistivity Vec");

  pipeline.gridOk = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Stage 4: build the FEM context (H(Curl) section, quadratures, Nédélec
   coefficients) and the Grid topology summary. */
static PetscErrorCode test_e2e_step4_setupFEMAndGrid(void) {
  PetscFunctionBeginUser;
  if (!pipeline.gridOk) TEST_SKIP("step3 (importGrid) did not complete");

  PetscCall(setupFEMContext(&pipeline.params, pipeline.dm, &pipeline.fem));
  PetscCall(setupGrid(&pipeline.params, &pipeline.dm, &pipeline.grid));

  ASSERT_INT_EQ(pipeline.grid.dim, 3);
  ASSERT_TRUE(pipeline.grid.numCellsGlobal > 0, "mesh must have cells");
  ASSERT_TRUE(pipeline.fem.numDofInCell > 0, "FEM context must report DOFs per cell");

  pipeline.femOk = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Stage 5: assemble RHS (B) and LHS (A, plus optional gradient G). */
static PetscErrorCode test_e2e_step5_assemble(void) {
  PetscFunctionBeginUser;
  if (!pipeline.femOk)     TEST_SKIP("step4 (setupFEMContext/setupGrid) did not complete");
  if (!pipeline.sourcesOk) TEST_SKIP("step2 (setupSources) did not complete");

  PetscCall(assembleCsemRHS(&pipeline.params, pipeline.sources, pipeline.dm, &pipeline.fem,
                            &pipeline.B));
  PetscCall(assembleCsemLHS(&pipeline.params, pipeline.sources, pipeline.dm, pipeline.grid,
                            &pipeline.fem, pipeline.resistivity, &pipeline.A, &pipeline.G));

  ASSERT_TRUE(pipeline.A != NULL, "LHS matrix A not created");
  ASSERT_TRUE(pipeline.B != NULL, "RHS matrix B not created");

  pipeline.assemblyOk = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Stage 6: solve the linear system A X = B with KSP. */
static PetscErrorCode test_e2e_step6_solve(void) {
  PetscFunctionBeginUser;
  if (!pipeline.assemblyOk) TEST_SKIP("step5 (assemble) did not complete");

  PetscCall(solveCsemSystem(&pipeline.params, pipeline.dm, pipeline.A, pipeline.B, pipeline.G,
                            &pipeline.X));
  ASSERT_TRUE(pipeline.X != NULL, "solution X not created");

  pipeline.solverOk = PETSC_TRUE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Stage 7: evaluate the fields at the receivers and write the response file. */
static PetscErrorCode test_e2e_step7_postprocess(void) {
  PetscFunctionBeginUser;
  if (!pipeline.solverOk) TEST_SKIP("step6 (solve) did not complete");

  PetscCall(computeFields(&pipeline.params, pipeline.sources, pipeline.dm, &pipeline.fem,
                          pipeline.X));
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char** argv) {
  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));

  PetscPrintf(PETSC_COMM_WORLD, "Running e2e integration test (full forward pipeline)...\n\n");

  RUN_TEST(test_e2e_step1_readParams);
  RUN_TEST(test_e2e_step2_setupSources);
  RUN_TEST(test_e2e_step3_importGrid);
  RUN_TEST(test_e2e_step4_setupFEMAndGrid);
  RUN_TEST(test_e2e_step5_assemble);
  RUN_TEST(test_e2e_step6_solve);
  RUN_TEST(test_e2e_step7_postprocess);

  TEST_SUMMARY();

  /* PETSc *Destroy functions are NULL-safe, so unconditional cleanup is OK
     even if a stage failed and left some handles uninitialized. */
  PetscCall(MatDestroy(&pipeline.X));
  PetscCall(MatDestroy(&pipeline.A));
  PetscCall(MatDestroy(&pipeline.B));
  PetscCall(MatDestroy(&pipeline.G));
  if (pipeline.femOk) PetscCall(destroyFEMContext(&pipeline.fem));
  PetscCall(VecDestroy(&pipeline.resistivity));
  PetscCall(DMDestroy(&pipeline.dm));
  PetscCall(PetscFree(pipeline.sources.sourceArray));

  PetscInt failures = petgemTestFailures;
  PetscCall(PetscFinalize());
  return failures != 0 ? 1 : 0;
}
