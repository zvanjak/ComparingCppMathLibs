///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Algebra_core.h                                                      ///
///  Description: Aggregate header for operations on algebraic structures             ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////

/// @file Algebra_core.h
/// @brief Aggregate header for algorithms on algebraic structures.
/// This header includes law checks, finite-group algorithms, group actions,
/// modular arithmetic algorithms, finite-field matrix operations, polynomial
/// algorithms, and representation algorithms.
///
/// Main algorithms included here:
/// - CheckClosure, CheckAssociativity, CheckIdentity, CheckInverses, CheckGroupLaws, CheckRingLaws, and CheckFieldLaws
/// - ElementOrder, CayleyTable, GeneratedSubgroup, ConjugacyClass, MakeCayleyGraphData, and GroupCenter
/// - Orbit, Stabilizer, FixedObjects, OrbitPartition, and BurnsideOrbitCount
/// - ExtendedGcd, ModularInverse, ModularPow, ChineseRemainder, and EulerPhi
/// - MatrixInverse and determinant helpers over finite fields
/// - PolynomialGcd, PolynomialExtendedGcd, PolynomialPowMod, and IsIrreducible
/// - VerifyRepresentation, Character, InvariantProjection, and SymmetrizeVector

#if !defined MML_CORE_ALGEBRA_H
#define MML_CORE_ALGEBRA_H

#include <mml/base/Algebra/Algorithms/AlgebraLawChecks.h>
#include <mml/base/Algebra/Algorithms/FiniteGroupAlgorithms.h>
#include <mml/base/Algebra/Algorithms/GroupActionAlgorithms.h>
#include <mml/base/Algebra/Algorithms/ModularArithmeticAlgorithms.h>
#include <mml/base/Algebra/Algorithms/FieldMatrixAlgorithms.h>
#include <mml/base/Algebra/Algorithms/PolynomialAlgorithms.h>
#include <mml/base/Algebra/Algorithms/RepresentationAlgorithms.h>

#endif // MML_CORE_ALGEBRA_H