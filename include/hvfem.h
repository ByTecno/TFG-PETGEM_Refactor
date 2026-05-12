/*
  Filename: hvfem.h
  Author: Octavio Castillo Reyes (UPC/BSC)
  Date: 2025-09-05

  Description:
  This file contains a collection of definitions for
  high-order vector finite element functions that are used
  throughout the PETGEM project.

  Usage:
  Include this file in your source code to utilize the hvfem
  functions. For example: #include "hvfem.h"
*/

#ifndef HVFEM_H
#define HVFEM_H

#include "constants.h"
#include "grid.h"
#include "inputs.h"
#include <petsc.h>
#include <petscdmplex.h>


typedef struct {
  PetscInt numPoints;
  PetscReal* points;
  PetscReal* weights;
} Quadrature1D;

typedef struct {
  PetscInt numPoints;
  PetscReal** points;
  PetscReal* weights;
} Quadrature2D;

typedef struct {
  PetscInt numPoints;
  PetscReal** points;
  PetscReal* weights;
} Quadrature3D;


typedef struct {

  /* Compute nedelec coefficients (for given nord)*/
  PetscErrorCode (*computeCoefficients) (
    PetscReal** coeffs,
    PetscReal** Dx_Ni,
    PetscReal** Dy_Ni,
    PetscReal** Dz_Ni
  );

  /* Evaluate basis functions at given point */
  PetscErrorCode (*computeBasisFunctions) (
    const PetscReal point[NUM_DIMENSIONS],
    const PetscReal jacobian[NUM_DIMENSIONS][NUM_DIMENSIONS],
    const PetscReal* const* coeffs,
    PetscReal** Ni
  );

  /* Evaluate basis function curls */
  PetscErrorCode (*computeBasisCurls) (
    const PetscReal* const* Dx_Ni,
    const PetscReal* const* Dy_Ni,
    const PetscReal* const* Dz_Ni,
    const PetscReal         jacobian[NUM_DIMENSIONS][NUM_DIMENSIONS],
    const PetscReal         detJacobian,
    PetscReal**             NiCurl
  );

  /* Compute mass and stiffness elemental matrices */
  PetscErrorCode (*computeElementalMatsLoop) (
    const PetscInt      numDofInCell,
    const Cell*         cell,
    const Quadrature3D* quadrature,
    const PetscReal         e_r[NUM_DIMENSIONS][NUM_DIMENSIONS],
    const PetscReal         mu_r[NUM_DIMENSIONS][NUM_DIMENSIONS],
    PetscReal**             coeffs,
    PetscReal**             Dx_Ni,
    PetscReal**             Dy_Ni,
    PetscReal**             Dz_Ni,
    PetscReal**             Ni,
    PetscReal**             NiCurl,
    PetscReal**         Me,
    PetscReal**         Ke
  );

  /* Integrate gradient contribution over a single edge for one H1 dof.
   * Wraps the quadrature loop and advances m by the number of edge dofs. */
  PetscErrorCode (*integrateEdgeGradient)(
    const PetscInt      h1Dof,
    const PetscInt      edge,
    const Cell*         cell,
    const Quadrature1D* quadrature,
    const PetscReal     edgeJacobian[NUM_DIMENSIONS],
    const PetscReal     edgeUnitVector[NUM_DIMENSIONS],
    const PetscReal     origin[NUM_DIMENSIONS],
    const PetscReal     normJacobian,
    PetscReal*          ShapH,
    PetscReal**         GradH,
    PetscReal**         gradientMatrix,
    PetscInt*           m
  );

  /* Insert per-cell gradient matrix closure into the global G matrix.
   * Different orders may pack closure entries differently. */
  PetscErrorCode (*insertGradientClosure)(
    const PetscInt    numDofInCell,
    const PetscInt    numH1DofInCell,
    PetscReal**       gradientMatrix,
    PetscScalar*      closureBuffer,
    Mat               G,
    const PetscInt    numDofIndices,
    const PetscInt*   dofIndices,
    const PetscInt    numH1DofIndices,
    const PetscInt*   H1dofIndices
  );

  /* Post-assembly cleanup of the global gradient matrix (e.g. drop zero
   * entries). Called once after MatAssemblyEnd; may be a no-op. */
  PetscErrorCode (*finalizeGradientMatrix)(
    Mat G
  );
} NedelecOps;


/* FEM Context struct */

typedef struct {
  /* Base order */
  PetscInt nord;

  /* DOFs */
  PetscInt numDofInVertex;
  PetscInt numDofInEdge;
  PetscInt numDofInFace;
  PetscInt numDofInVolume;
  PetscInt numDofInCell;
  PetscInt numH1DofInCell;

  /* DM for space H1 */
  DM H1dm;

  /* Precalculated coefficients */
  PetscReal** nedelecCoeffs;
  PetscReal** Dx_Ni;
  PetscReal** Dy_Ni;
  PetscReal** Dz_Ni;

  /* Precalculated quadratures */
  Quadrature1D quadrature_1d;
  Quadrature3D quadrature_3d;

  /* Dispatch table for nedelec operations */
  NedelecOps ops;

} FEMContext; 

PetscErrorCode setupFEMContext(const csemParams* params, DM dm, FEMContext* fem);

PetscErrorCode destroyFEMContext(FEMContext* fem);


PetscErrorCode printCellEntities(DM dm, PetscInt cell);

PetscErrorCode computeCellJacobian(Cell* cell);

PetscErrorCode computeCellOrientation(Cell* cell);

PetscErrorCode computeNum1DQuadraturePoints(const PetscInt nord, Quadrature1D* quadrature);

PetscErrorCode computeNum2DQuadraturePoints(const PetscInt nord, Quadrature2D* quadrature);

PetscErrorCode computeNum3DQuadraturePoints(const PetscInt nord, Quadrature3D* quadrature);

PetscErrorCode compute1DQuadraturePoints(Quadrature1D* quadrature);

PetscErrorCode compute3DQuadraturePoints(Quadrature3D* quadrature);

PetscErrorCode tetrahedronXYZToReference(const PetscReal coordinates[NUM_VERTICES_PER_CELL * NUM_DIMENSIONS],
                                         const PetscReal point[NUM_DIMENSIONS], PetscReal XiEtaZeta[NUM_DIMENSIONS]);

PetscErrorCode computeVectorRotation(const PetscReal azimuth, const PetscReal dip, PetscReal rotationVector[NUM_DIMENSIONS]);

PetscErrorCode computeElementalMatrices(const FEMContext* fem, const PetscInt numDofInCell, const Cell* cell, const Quadrature3D* quadrature,
                                        PetscReal** Me, PetscReal** Ke);

PetscErrorCode computeNedelecOrder1BasisFunctions(const PetscReal point[NUM_DIMENSIONS],
                                                  const PetscReal jacobian[NUM_DIMENSIONS][NUM_DIMENSIONS], const PetscReal* const* coeffs,
                                                  PetscReal** Ni);

PetscErrorCode computeNedelecOrder1BasisFunctionCurls(const PetscReal* const* Dx_Ni, const PetscReal* const* Dy_Ni,
                                                      const PetscReal* const* Dz_Ni,
                                                      const PetscReal jacobian[NUM_DIMENSIONS][NUM_DIMENSIONS], const PetscReal detJacobian,
                                                      PetscReal** NiCurl);

PetscErrorCode computeNedelecOrder1Coefficients(PetscReal** coeffs, PetscReal** Dx_Ni, PetscReal** Dy_Ni,
                                                PetscReal** Dz_Ni);

PetscErrorCode computeElementalGradientMatrix(const FEMContext* fem, const PetscInt numDofInCell, const PetscInt numH1DofInCell,
                                              const Cell* cell, const Quadrature1D* quadrature, PetscReal** gradientMatrix);

PetscErrorCode printCellEntities(const DM dm, const PetscInt cell);

PetscErrorCode checkDiscreteGradientKernel(const PetscReal* M, const PetscReal* G, const PetscInt m, const PetscInt n, const PetscInt cell);

#endif
