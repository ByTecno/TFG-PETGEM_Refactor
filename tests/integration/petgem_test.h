/*
  Filename: petgem_test.h
  Author: Ángel Jiménez Torres

  Description:
  Minimal unit-testing helpers for PETGEM, built directly on top of PETSc.
  No external dependencies: each test is a function returning PetscErrorCode,
  assertions report failures through a global counter, and the test runner
  (RUN_TEST) prints a [PASS]/[FAIL] line per test. The enclosing main() is
  expected to call PetscInitialize() before running tests and to return a
  non-zero status when petgemTestFailures != 0.

  Usage:
  Include this file in a test source file. Define test functions of the form
      static PetscErrorCode test_something(void) {
          ASSERT_REAL_NEAR(actual, expected, 1e-12);
          return PETSC_SUCCESS;
      }
  and invoke them from main() with RUN_TEST(test_something).
*/

#ifndef PETGEM_TEST_H
#define PETGEM_TEST_H

#include <petsc.h>

/* Global failure counter, shared across all assertions in a test binary. */
static PetscInt petgemTestFailures = 0;

/*
  Per-test skip flag and global skip counter. A sub-test can call
  TEST_SKIP("reason") to bail out without counting as a failure — useful in
  e2e tests where step N has no point in running if step N-1 already failed.
  RUN_TEST checks the flag after each test and reports [SKIP] accordingly.
*/
static PetscBool petgemTestSkipped = PETSC_FALSE;
static PetscInt  petgemTestSkips   = 0;

/*
  Error handler that propagates the error code without printing anything. Use it
  around calls that are expected to fail, so error-path tests stay quiet:

      PetscPushErrorHandler(petgemSilentErrorHandler, NULL);
      PetscErrorCode ierr = functionThatShouldFail(...);
      PetscPopErrorHandler();
      ASSERT_TRUE(ierr != PETSC_SUCCESS, "...");

  Defined here (rather than using PetscIgnoreErrorHandler) so the tests do not
  depend on which named handlers a given PETSc version exposes. `static inline`
  keeps it from tripping -Wunused-function in tests that never call it.
*/
static inline PetscErrorCode petgemSilentErrorHandler(MPI_Comm comm, int line, const char* fun, const char* file,
                                                      PetscErrorCode n, PetscErrorType p, const char* mess, void* ctx) {
  (void)comm;
  (void)line;
  (void)fun;
  (void)file;
  (void)p;
  (void)mess;
  (void)ctx;
  return n;
}

/*
  Report a failed assertion: print location and message, bump the failure
  counter, and return early from the current test function.
*/
#define TEST_FAIL(fmt, ...)                                                                       \
  do {                                                                                            \
    petgemTestFailures++;                                                                         \
    PetscPrintf(PETSC_COMM_WORLD, "      assertion failed at %s:%d: " fmt "\n", __FILE__,         \
                __LINE__, ##__VA_ARGS__);                                                         \
    PetscFunctionReturn(PETSC_SUCCESS);                                                           \
  } while (0)

/*
  Mark the current test as skipped and return. The enclosing RUN_TEST will
  print [SKIP] instead of [PASS]. Use this when a prerequisite condition
  (e.g., a previous pipeline stage in an e2e test) was not met.
*/
#define TEST_SKIP(reason)                                                                         \
  do {                                                                                            \
    petgemTestSkipped = PETSC_TRUE;                                                               \
    PetscPrintf(PETSC_COMM_WORLD, "      skipped: %s\n", (reason));                               \
    PetscFunctionReturn(PETSC_SUCCESS);                                                           \
  } while (0)

/* Assert that a boolean condition holds. */
#define ASSERT_TRUE(cond, msg)                                                                    \
  do {                                                                                            \
    if (!(cond)) TEST_FAIL("expected true: %s", (msg));                                           \
  } while (0)

/* Assert integer equality. */
#define ASSERT_INT_EQ(actual, expected)                                                           \
  do {                                                                                            \
    PetscInt _a = (PetscInt)(actual);                                                             \
    PetscInt _e = (PetscInt)(expected);                                                           \
    if (_a != _e)                                                                                 \
      TEST_FAIL("expected %s == %" PetscInt_FMT ", got %" PetscInt_FMT, #actual, _e, _a);         \
  } while (0)

/* Assert two reals are equal within an absolute tolerance. */
#define ASSERT_REAL_NEAR(actual, expected, tol)                                                   \
  do {                                                                                            \
    PetscReal _a = (PetscReal)(actual);                                                           \
    PetscReal _e = (PetscReal)(expected);                                                         \
    PetscReal _t = (PetscReal)(tol);                                                              \
    if (PetscAbsReal(_a - _e) > _t)                                                               \
      TEST_FAIL("expected %s ~= %g (tol %g), got %g (|diff| %g)", #actual, (double)_e, (double)_t, \
                (double)_a, (double)PetscAbsReal(_a - _e));                                        \
  } while (0)

/* Assert two real arrays of length n are equal element-wise within tol. */
#define ASSERT_REAL_ARRAY_NEAR(actual, expected, n, tol)                                          \
  do {                                                                                            \
    for (PetscInt _i = 0; _i < (PetscInt)(n); _i++) {                                             \
      PetscReal _a = (actual)[_i];                                                                \
      PetscReal _e = (expected)[_i];                                                              \
      PetscReal _t = (PetscReal)(tol);                                                            \
      if (PetscAbsReal(_a - _e) > _t)                                                             \
        TEST_FAIL("array %s[%" PetscInt_FMT "] expected ~= %g (tol %g), got %g", #actual, _i,     \
                  (double)_e, (double)_t, (double)_a);                                            \
    }                                                                                             \
  } while (0)

/*
  Run a single test function. Records the failure count before the test so we
  can tell whether this particular test added any failures, and prints a status
  line accordingly.
*/
#define RUN_TEST(fn)                                                                              \
  do {                                                                                            \
    PetscInt _before = petgemTestFailures;                                                        \
    petgemTestSkipped = PETSC_FALSE;                                                              \
    PetscErrorCode _ierr = fn();                                                                  \
    if (_ierr) {                                                                                  \
      petgemTestFailures++;                                                                       \
      PetscPrintf(PETSC_COMM_WORLD, "[FAIL] %-45s (returned error %d)\n", #fn, (int)_ierr);       \
    } else if (petgemTestFailures > _before) {                                                    \
      PetscPrintf(PETSC_COMM_WORLD, "[FAIL] %s\n", #fn);                                          \
    } else if (petgemTestSkipped) {                                                               \
      petgemTestSkips++;                                                                          \
      PetscPrintf(PETSC_COMM_WORLD, "[SKIP] %s\n", #fn);                                          \
    } else {                                                                                      \
      PetscPrintf(PETSC_COMM_WORLD, "[PASS] %s\n", #fn);                                          \
    }                                                                                             \
  } while (0)

/* Print a summary line; intended to be called once at the end of main(). */
#define TEST_SUMMARY()                                                                            \
  do {                                                                                            \
    if (petgemTestFailures == 0 && petgemTestSkips == 0)                                          \
      PetscPrintf(PETSC_COMM_WORLD, "\nAll unit tests passed.\n");                                \
    else if (petgemTestFailures == 0)                                                             \
      PetscPrintf(PETSC_COMM_WORLD, "\nAll unit tests passed (%" PetscInt_FMT " skipped).\n",     \
                  petgemTestSkips);                                                               \
    else                                                                                          \
      PetscPrintf(PETSC_COMM_WORLD,                                                               \
                  "\n%" PetscInt_FMT " unit test assertion(s) failed (%" PetscInt_FMT             \
                  " skipped).\n",                                                                 \
                  petgemTestFailures, petgemTestSkips);                                           \
  } while (0)

#endif /* PETGEM_TEST_H */
