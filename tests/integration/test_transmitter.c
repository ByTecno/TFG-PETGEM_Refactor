/*
  Filename: test_transmitter.c
  Author: Ángel Jiménez Torres

  Description:
  Unit tests for the transmitter module. setupCsemSource parses a CSEM source
  definition file (frequency followed by one line per dipole source). The tests
  write small fixture files to a temporary path, parse them, and check the
  populated CsemSourceSet. Error handling (missing file) is also exercised.
*/

#include "transmitter.h"
#include "petgem_test.h"
#include <stdio.h>
#include <unistd.h>

/* Write 'content' to 'path', returning an error if the file cannot be opened. */
static PetscErrorCode writeFixture(const char* path, const char* content) {
  PetscFunctionBeginUser;
  FILE* f = fopen(path, "w");
  PetscCheck(f, PETSC_COMM_WORLD, PETSC_ERR_FILE_OPEN, "cannot create fixture %s", path);
  fputs(content, f);
  fclose(f);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Build a csemParams pointing at the given source file. */
static void makeParams(csemParams* params, const char* sourceFile) {
  params->mode = MODE_FORWARD;
  PetscStrncpy(params->common.sourceFilename, sourceFile, sizeof(params->common.sourceFilename));
}

/* A file with comments and a blank line: frequency plus two
   sources must be parsed exactly. */
static PetscErrorCode test_setupCsemSource_twoSources(void) {
  PetscFunctionBeginUser;

  /* Create the fixture (test file) */
  const char* path = "/tmp/petgem_test_sources_two.txt";
  const char* content = "# frequency in Hz\n"
                        "1.0\n"
                        "\n"
                        "# x y z current length dip azimuth\n"
                        "100.0 200.0 -300.0 1.0 1.0 0.0 90.0\n"
                        "400.0 500.0 -600.0 2.0 1.0 30.0 45.0\n";
  PetscCall(writeFixture(path, content));

  /* Set params values (sourceFile) */
  csemParams params;
  CsemSourceSet sources;
  makeParams(&params, path);
  PetscCall(setupCsemSource(&params, &sources));

  /* Check that all values are accurate to the file */
  ASSERT_REAL_NEAR(sources.freq, 1.0, 1e-12);
  ASSERT_INT_EQ(sources.numSources, 2);

  ASSERT_REAL_NEAR(sources.sourceArray[0].position[0], 100.0, 1e-9);
  ASSERT_REAL_NEAR(sources.sourceArray[0].position[1], 200.0, 1e-9);
  ASSERT_REAL_NEAR(sources.sourceArray[0].position[2], -300.0, 1e-9);
  ASSERT_REAL_NEAR(sources.sourceArray[0].current, 1.0, 1e-9);
  ASSERT_REAL_NEAR(sources.sourceArray[0].azimuthAngle, 90.0, 1e-9);

  ASSERT_REAL_NEAR(sources.sourceArray[1].position[0], 400.0, 1e-9);
  ASSERT_REAL_NEAR(sources.sourceArray[1].current, 2.0, 1e-9);
  ASSERT_REAL_NEAR(sources.sourceArray[1].dipAngle, 30.0, 1e-9);
  ASSERT_REAL_NEAR(sources.sourceArray[1].azimuthAngle, 45.0, 1e-9);

  /* Free space (sourceArray + fixture)*/
  PetscCall(PetscFree(sources.sourceArray));
  unlink(path);

  PetscFunctionReturn(PETSC_SUCCESS);
}

/* A file with a single source still parses correctly. */
static PetscErrorCode test_setupCsemSource_singleSource(void) {
  PetscFunctionBeginUser;

  /* Create the fixture (test file) */
  const char* path = "/tmp/petgem_test_sources_one.txt";
  PetscCall(writeFixture(path, "2.5\n10 20 30 3.0 1.5 10.0 20.0\n"));

  /* Set params values (sourceFile) */
  csemParams params;
  CsemSourceSet sources;
  makeParams(&params, path);
  PetscCall(setupCsemSource(&params, &sources));

  /* Check that all values are accurate to the file */
  ASSERT_REAL_NEAR(sources.freq, 2.5, 1e-12);
  ASSERT_INT_EQ(sources.numSources, 1);
  ASSERT_REAL_NEAR(sources.sourceArray[0].length, 1.5, 1e-9);

  /* Free space (sourceArray + fixture)*/
  PetscCall(PetscFree(sources.sourceArray));
  unlink(path);

  PetscFunctionReturn(PETSC_SUCCESS);
}

/* A non-existent source file must make setupCsemSource fail rather than crash. */
static PetscErrorCode test_setupCsemSource_missingFile(void) {
  PetscFunctionBeginUser;

  /* Set params sourceFile as a non-existent file */
  csemParams params;
  CsemSourceSet sources;
  makeParams(&params, "/tmp/petgem_test_does_not_exist.txt");

  /* Suppress PETSc's error trace: we expect (and check for) failure. */
  PetscPushErrorHandler(petgemSilentErrorHandler, NULL);
  PetscErrorCode ierr = setupCsemSource(&params, &sources);
  PetscPopErrorHandler();

  ASSERT_TRUE(ierr != PETSC_SUCCESS, "missing source file should return an error");
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char** argv) {
  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));

  PetscPrintf(PETSC_COMM_WORLD, "Running transmitter unit tests...\n\n");

  RUN_TEST(test_setupCsemSource_twoSources);
  RUN_TEST(test_setupCsemSource_singleSource);
  RUN_TEST(test_setupCsemSource_missingFile);

  TEST_SUMMARY();

  PetscInt failures = petgemTestFailures;
  PetscCall(PetscFinalize());
  return failures != 0 ? 1 : 0;
}
