/*
 * Filename: solver.c
 * Author: Octavio Castillo Reyes (UPC/BSC)
 * Date: 2025-09-04
 *
 * Description:
 * This file contains functions for handling input data and
 * user parameters in a PETGEM simulation. It includes
 * functions for parsing input data, and processing
 * user-provided parameters. The functions in this file
 * facilitate the setup and configuration of the PETGEM
 * code.
 *
 * Usage:
 * Include this file in your source code to utilize the
 * input functions. For example: #include "inputs.h"
 */

/* C libraries */
#include <stdio.h>
#include <sys/stat.h>
#include <time.h>

/* PETSc libraries */
#include <petsc.h>
#include <petscsys.h>

/* PETGEM functions */
#include "common.h"
#include "inputs.h"

/**
 * @brief Reads, parses, and validates user-provided CSEM simulation parameters from PETSc options.
 *
 * @param[in] size The total number of MPI tasks (MPI_Comm_size).
 * @param[out] params Pointer to a `csemParams` struct to populate with validated parameters.
 *
 * @return PetscErrorCode
 *   - PETSC_SUCCESS on successful parsing and validation.
 *   - PETSC_ERR_ARG_NULL or other PETSc error codes if mandatory parameters are missing or invalid.
 *
 * @details
 * This function reads required CSEM simulation parameters from the PETSc options database
 * (command-line options or options file) and populates the `params` structure. It also
 * performs basic validation of mandatory parameters and value ranges. The following
 * options are read:
 *
 * - `-mesh_filename`        : Path to the mesh file (mandatory, HDF5 format).
 * - `-receivers_filename`   : Path to the receivers file (mandatory, HDF5 format).
 * - `-output_dir`           : Directory where output files will be written (mandatory).
 * - `-output_filename`      : Base name for output files (mandatory).
 * - `-nord`                 : Finite element basis order (integer, 1 ≤ nord ≤ 3, mandatory).
 * - `-source_filename`      : Path to the source definition file (mandatory).
 *
 * The function performs the following:
 * 1. Checks that each mandatory parameter is provided.
 * 2. Validates that `nord` is within the allowed range (1–3).
 * 3. Copies all string parameters into the `params` struct safely using `PetscStrncpy`.
 * 4. Stores the number of MPI tasks in `params->numMPITasks`.
 * 5. Creates the output directory if it does not exist by calling `createDirectory`.
 *
 * @note
 * - If any mandatory parameter is missing or invalid, the function terminates with an
 *   informative PETSc error message.
 * - This function is intended to be called **before any simulation setup** to ensure all
 *   required parameters are present and valid.
 */
PetscErrorCode readCsemParams(csemParams* params) {
   PetscFunctionBeginUser;
   PetscBool flg;

   /* --- COMMON PARAMETERS --- */

   /* Check is a valid basis order */
   PetscCall(PetscOptionsGetInt(NULL, NULL, "-nord", &params->common.nord, &flg));
   PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_ARG_NULL,
              "Exiting: Nord parameter missing. Mandatory "
              "parameter required for simulation.\n");
   /* Check is a valid basis order */
   PetscCheck(params->common.nord >= 1 && params->common.nord <= 3, PETSC_COMM_WORLD, PETSC_ERR_ARG_OUTOFRANGE,
              "Exiting: Nord parameter out of valid range "
              "(nord = 1, 2, 3).\n");

   /* Number of MPI tasks */
   PetscCallMPI(MPI_Comm_size(PETSC_COMM_WORLD, &params->common.numMPITasks));

   /* Read mesh filename */
  PetscCall(PetscOptionsGetString(NULL, NULL, "-mesh_filename", params->common.meshFile, sizeof(params->common.meshFile), &flg));
  PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_USER, 
              "Exiting: Mesh file missing. Mandatory"
              "parameter required for simulation.\n");
         

   /* Read receivers filename (hdf5 format) */
   PetscCall(PetscOptionsGetString(NULL, NULL, "-receivers_filename", params->common.receiversFile, sizeof(params->common.receiversFile), &flg));
   PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_ARG_NULL,
              "Exiting: Receivers file missing. Mandatory "
              "parameter required for simulation.\n");

   /* Read source filename */
   PetscCall(PetscOptionsGetString(NULL, NULL, "-source_filename", params->common.sourceFilename, sizeof(params->common.sourceFilename), &flg));
   PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_ARG_NULL,
              "Exiting: Source filename missing. Mandatory "
              "parameter required for simulation.\n");

   /* Read output directory */
   PetscCall(PetscOptionsGetString(NULL, NULL, "-output_dir", params->common.outputDirectory, sizeof(params->common.outputDirectory), &flg));
   PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_ARG_NULL,
              "Exiting: Output directory missing. Mandatory "
              "parameter required for simulation.\n");

   /* Read output filename */
   PetscCall(PetscOptionsGetString(NULL, NULL, "-output_filename", params->common.outputFilename, sizeof(params->common.outputFilename), &flg));
   PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_ARG_NULL,
              "Exiting: Output filename missing. Mandatory "
              "parameter required for simulation.\n");


   /* --- MODE SPECIFIC PARAMETERS --- */
   switch (params->common.mode) {
      
      case MODE_FORWARD:
         break; /* No additional parameters as of now */

      case MODE_INVERSION:
         
         /* Observed data file */
         PetscCall(PetscOptionsGetString(NULL, NULL, "-observed_data_file", params->specific.inversion.observedDataFile, sizeof(params->specific.inversion.observedDataFile), &flg));
         PetscCheck(flg, PETSC_COMM_WORLD, PETSC_ERR_USER, "Option -observed_data_file is required");
         
         /* Inversion control */
         params->specific.inversion.maxIter            = 80;
         params->specific.inversion.lbfgsMemory        = 5;
         params->specific.inversion.lambda             = 0.1;
         params->specific.inversion.errorLevel         = 0.01;
         params->specific.inversion.gtol               = 1e-5;
         params->specific.inversion.diagGradientWeight = 0.0;

         PetscCall(PetscOptionsGetInt(NULL, NULL, "-inv_max_iter", &params->specific.inversion.maxIter, NULL));
         PetscCall(PetscOptionsGetInt(NULL, NULL, "-inv_lbfgs_memory", &params->specific.inversion.lbfgsMemory, NULL));
         PetscCall(PetscOptionsGetReal(NULL, NULL, "-inv_lambda", &params->specific.inversion.lambda, NULL));
         PetscCall(PetscOptionsGetReal(NULL, NULL, "-inv_error_level", &params->specific.inversion.errorLevel, NULL));
         PetscCall(PetscOptionsGetReal(NULL, NULL, "-inv_gtol", &params->specific.inversion.gtol, NULL));
         PetscCall(PetscOptionsGetReal(NULL, NULL, "-inv_diag_weight", &params->specific.inversion.diagGradientWeight, NULL));
         
         /* numFreqs/allFreqs/invSources are populated later by
             * setupInversionSources (from the sources file). */
         params->specific.inversion.numFreqs = 0;

         MPI_Comm comm = PETSC_COMM_WORLD;
         PetscCall(PetscPrintf(comm, "\n Inversion parameters:\n"));
         PetscCall(PetscPrintf(comm, "   Basis order (nord)  = %" PetscInt_FMT "\n", params->common.nord));
         PetscCall(PetscPrintf(comm, "   Receivers file      = %s\n", params->common.receiversFile));
         PetscCall(PetscPrintf(comm, "   Observed data file  = %s\n", params->specific.inversion.observedDataFile));
         PetscCall(PetscPrintf(comm, "   Max iterations      = %" PetscInt_FMT "\n", params->specific.inversion.maxIter));
         PetscCall(PetscPrintf(comm, "   L-BFGS memory (M)   = %" PetscInt_FMT "\n", params->specific.inversion.lbfgsMemory));
         PetscCall(PetscPrintf(comm, "   Lambda (Tikhonov)   = %g\n", (double)params->specific.inversion.lambda));
         PetscCall(PetscPrintf(comm, "   Error level         = %g\n", (double)params->specific.inversion.errorLevel));

         PetscCall(PetscPrintf(PETSC_COMM_WORLD, ">>> Iniciando PETGEM en modo INVERSION...\n"));
         break;
   }

   PetscFunctionReturn(PETSC_SUCCESS);
}