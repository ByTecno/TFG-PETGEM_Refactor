/*
  Filename: assembly.h
  Author: Octavio Castillo Reyes (UPC/BSC)
  Date: 2024-10-02

  Description:
  This file contains a collection of definitions for
  assembly functions that are used throughout the PETGEM
  project.

  Usage:
  Include this file in your source code to utilize the
  assembly functions. For example: #include "assembly.h"
*/

#ifndef ASSEMBLY_H
#define ASSEMBLY_H

#include "grid.h"
#include "inputs.h"
#include "hvfem.h"
#include "transmitter.h"
#include <petsc.h>

/* Element loop assembly mode.
 *   COMBINED: forward problem. Builds A = K - constFactor * M in a single matrix.
 *   SPLIT:    inverse problem. Keeps mass (M) and stiffness (K) matrices
 *             separate so sensitivities w.r.t. the model can be computed
 *             without recomputing elemental matrices.
 */
typedef enum {
  ASSEMBLY_COMBINED,
  ASSEMBLY_SPLIT
} AssemblyMode;

PetscErrorCode assembleCsemRHS(const csemParams* params, const CsemSourceSet sources, const DM dm, const FEMContext* fem, Mat* B);

PetscErrorCode assembleCsemLHS(const csemParams* params, const CsemSourceSet sources, const DM dm, const Grid grid, const FEMContext* fem, const Vec resistivity,
                               Mat* A, Mat* G);

#endif
