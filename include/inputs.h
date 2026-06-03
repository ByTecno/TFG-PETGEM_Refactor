/*
  Filename: inputs.h
  Author: Octavio Castillo Reyes (UPC/BSC)
  Date: 2025-09-05

  Description:
  This file contains a collection of definitions for user
  input functions that are used throughout the PETGEM
  project. These functions include operations for printing
  and timers.

  Usage:
  Include this file in your source code to utilize the input
  functions. For example: #include "inputs.h"
*/

#ifndef INPUTS_H
#define INPUTS_H

#include <petsc.h>
#include <string.h>

/* Execution mode */
typedef enum {
    MODE_FORWARD,
    MODE_INVERSION
} SimMode;

/* Shared parameters by all modes */
typedef struct {
    PetscInt nord;
    PetscMPIInt numMPITasks;
    char receiversFile[PETSC_MAX_PATH_LEN];
    char sourceFilename[PETSC_MAX_PATH_LEN];
    char outputDirectory[PETSC_MAX_PATH_LEN];
    char outputFilename[PETSC_MAX_PATH_LEN];
    char meshFile[PETSC_MAX_PATH_LEN];
} CommonParams;

/* Forward mode currently has no specific parameters */
typedef struct {
    char _reserved;  /* Placeholder char to avoid compilation warning */
} ForwardParams;

/* Inversion mode specific parameters */
typedef struct {
    char observedDataFile[PETSC_MAX_PATH_LEN];
    PetscInt maxIter;
    PetscInt lbfgsMemory;
    PetscReal lambda;
    PetscReal errorLevel;
    PetscReal gtol;
    PetscReal diagGradientWeight;
    PetscInt numFreqs;
    
} InversionParams;

/* Multi-mode structure */
typedef struct {
    SimMode mode;
    CommonParams common;
    union {
        ForwardParams forward;
        InversionParams inversion;
    } specific;
} csemParams;

PetscErrorCode readCsemParams(csemParams* params);

#endif