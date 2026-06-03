/*
  Filename: test_common.c
  Author: Ángel Jiménez Torres

  Description:
  Unit tests for the common utilities. createDirectory is the one routine here
  with externally observable behaviour worth testing: it creates a directory if
  missing, succeeds silently if it already exists, and fails if the path exists
  but is not a directory. The tests operate on throwaway paths under /tmp.
*/

#include <petsc.h>
#include "common.h"
#include "petgem_test.h"
#include <stdio.h>
#include <sys/stat.h>
#include <unistd.h>

/* Return PETSC_TRUE if `path` exists and is a directory. */
static PetscBool isDirectory(const char* path) {
  struct stat st;
  if (stat(path, &st) != 0) return PETSC_FALSE;
  return S_ISDIR(st.st_mode) ? PETSC_TRUE : PETSC_FALSE;
}

/* A non-existent path is created as a directory. */
static PetscErrorCode test_createDirectory_creates(void) {
  PetscFunctionBeginUser;
  const char* path = "/tmp/petgem_test_newdir";
  rmdir(path); /* ensure clean state */

  PetscCall(createDirectory(path));
  ASSERT_TRUE(isDirectory(path), "directory should exist after createDirectory");

  rmdir(path);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Calling createDirectory on an existing directory is a no-op success. */
static PetscErrorCode test_createDirectory_idempotent(void) {
  PetscFunctionBeginUser;
  const char* path = "/tmp/petgem_test_existingdir";
  rmdir(path);

  PetscCall(createDirectory(path));
  PetscCall(createDirectory(path)); /* second call must also succeed */
  ASSERT_TRUE(isDirectory(path), "directory should still exist");

  rmdir(path);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* If the path exists but is a regular file, createDirectory must fail. */
static PetscErrorCode test_createDirectory_pathIsFile(void) {
  PetscFunctionBeginUser;
  const char* path = "/tmp/petgem_test_regularfile";

  /* Create a file on the specified path */
  FILE* f = fopen(path, "w");
  ASSERT_TRUE(f != NULL, "fixture file created");
  fclose(f);

  /* Try to create a directory on the same path */
  PetscPushErrorHandler(petgemSilentErrorHandler, NULL);
  PetscErrorCode ierr = createDirectory(path);
  PetscPopErrorHandler();

  ASSERT_TRUE(ierr != PETSC_SUCCESS, "createDirectory on a file should fail");

  unlink(path);
  PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char** argv) {
  PetscFunctionBeginUser;
  PetscCall(PetscInitialize(&argc, &argv, NULL, NULL));

  PetscPrintf(PETSC_COMM_WORLD, "Running common unit tests...\n\n");

  RUN_TEST(test_createDirectory_creates);
  RUN_TEST(test_createDirectory_idempotent);
  RUN_TEST(test_createDirectory_pathIsFile);

  TEST_SUMMARY();

  PetscInt failures = petgemTestFailures;
  PetscCall(PetscFinalize());
  return failures != 0 ? 1 : 0;
}
