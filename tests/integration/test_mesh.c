/*
  Filename: test_mesh.c
  Author: Ángel Jiménez Torres

  Description:
  Integration test for the mesh-loading pipeline. Exercises importGrid (HDF5
  read into a DMPlex) followed by setupGrid (boundary labels, H(curl) section,
  and topology statistics in the Grid struct), using the reference CSEM model
  mesh under tests/csem_model/. Verifies that the Grid struct is populated
  consistently and that a missing mesh file is reported as an error.
*/

#include "grid.h"
#include "inputs.h"
#include "petgem_test.h"
#include <string.h>

/* Build a minimal csemParams for forward mode pointing at the given mesh. */
static void makeParams(csemParams* params, const char* meshFile, PetscInt nord) {
  memset(params, 0, sizeof(*params));
  params->mode = MODE_FORWARD;
  params->common.nord = nord;
  params->common.numMPITasks = 1;
  PetscStrncpy(params->common.meshFile, meshFile, sizeof(params->common.meshFile));
}

/* Happy path: load the reference CSEM mesh, set up the grid, and verify
   that the Grid struct is populated with consistent, physically meaningful
   values. Exact counts are not pinned: those would couple the test to the
   specific .h5 file and are better suited to a separate snapshot test. */
static PetscErrorCode test_setupGrid_happyPath(void) {
  PetscFunctionBeginUser;

  csemParams params;
  DM dm = NULL;
  Vec resistivity = NULL;
  Grid grid;

  makeParams(&params, "tests/csem_model/model_p1.h5", 1);

  PetscCall(importGrid(&params, &dm, &resistivity));
  ASSERT_TRUE(dm != NULL, "importGrid should return a non-null DM");
  ASSERT_TRUE(resistivity != NULL, "importGrid should return a non-null resistivity Vec");

  PetscCall(setupGrid(&params, &dm, &grid));

  /* CSEM is a 3D problem, so the loaded DMPlex must report dim = 3. */
  ASSERT_INT_EQ(grid.dim, 3);

  /* Topology counts must be strictly positive: any valid tetrahedral mesh
     has cells, faces, edges and vertices. */
  ASSERT_TRUE(grid.numCellsGlobal    > 0, "numCellsGlobal > 0");
  ASSERT_TRUE(grid.numFacesGlobal    > 0, "numFacesGlobal > 0");
  ASSERT_TRUE(grid.numEdgesGlobal    > 0, "numEdgesGlobal > 0");
  ASSERT_TRUE(grid.numVerticesGlobal > 0, "numVerticesGlobal > 0");

  /* Running serially (-n 1) every rank owns the whole mesh, so local
     counts must equal global counts. */
  ASSERT_INT_EQ(grid.numCellsLocal,    grid.numCellsGlobal);
  ASSERT_INT_EQ(grid.numFacesLocal,    grid.numFacesGlobal);
  ASSERT_INT_EQ(grid.numEdgesLocal,    grid.numEdgesGlobal);
  ASSERT_INT_EQ(grid.numVerticesLocal, grid.numVerticesGlobal);

  /* DMPlex stratum ranges must be consistent: end > start and the span
     equals the local count for the corresponding entity. */
  ASSERT_INT_EQ(grid.cellEnd   - grid.cellStart,   grid.numCellsLocal);
  ASSERT_INT_EQ(grid.faceEnd   - grid.faceStart,   grid.numFacesLocal);
  ASSERT_INT_EQ(grid.edgeEnd   - grid.edgeStart,   grid.numEdgesLocal);
  ASSERT_INT_EQ(grid.vertexEnd - grid.vertexStart, grid.numVerticesLocal);

  /* Cleanup */
  PetscCall(VecDestroy(&resistivity));
  PetscCall(DMDestroy(&dm));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Error path: importGrid must fail (rather than crash) when the mesh file
   does not exist. */
static PetscErrorCode test_importGrid_missingFile(void) {
  PetscFunctionBeginUser;

  csemParams params;
  DM dm = NULL;
  Vec resistivity = NULL;

  makeParams(&params, "/tmp/petgem_test_mesh_does_not_exist.h5", 1);

  PetscPushErrorHandler(petgemSilentErrorHandler, NULL);
  PetscErrorCode ierr = importGrid(&params, &dm, &resistivity);
  PetscPopErrorHandler();

  ASSERT_TRUE(ierr != PETSC_SUCCESS, "missing mesh file should be rejected");
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char** argv) {
  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));

  PetscPrintf(PETSC_COMM_WORLD, "Running mesh integration tests...\n\n");

  RUN_TEST(test_setupGrid_happyPath);
  RUN_TEST(test_importGrid_missingFile);

  TEST_SUMMARY();

  PetscInt failures = petgemTestFailures;
  PetscCall(PetscFinalize());
  return failures != 0 ? 1 : 0;
}
