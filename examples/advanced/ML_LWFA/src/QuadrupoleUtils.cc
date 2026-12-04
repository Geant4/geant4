//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @file QuadrupoleUtils.cc
 * @brief Utility functions for updating quadrupole vectors in simulation
 * statistics.
 *
 * This header defines simple vector and state structures used to store
 * the position and momentum of particles as they pass through quadrupole
 * magnets. It also provides enumerations for identifying quadrupoles and
 * selecting specific components of their state, as well as a utility function
 * for setting individual values.
 *
 * The data is typically recorded at both the entrance (Begin) and exit (End)
 * of each quadrupole, and can be used for analysis, diagnostics, and
 * visualization of beam dynamics in accelerator simulations.
 *
 * Structures:
 *  - Vector3: 3D vector for position or momentum.
 *  - QuadrupoleState: State of a single quadrupole (position & momentum at
 * Begin/End).
 *  - RunTallyQuadrupoles: Collection of four quadrupoles plus total run energy.
 *
 * Enumerations:
 *  - QuadID: Identifies which quadrupole (Q1, Q2, Q3, Q4).
 *  - PositionType: Whether the value refers to the beginning or end of the
 * quadrupole.
 *  - VectorType: Whether the vector represents position or momentum.
 *  - Axis: Selects a vector component (X, Y, Z).
 *
 * Function:
 *  - SetQuadrupoleValue: Assigns a specific vector component of a quadrupole's
 * state.
 *
 * Example usage:
 * @code
 * SetQuadrupoleValue(stats, QuadID::Q1, PositionType::Begin,
 * VectorType::Position, Axis::X, 0.1f);
 * @endcode
 *
 * @authors Arnaud HUBER
 * @authors Alexei SYTOV
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "QuadrupoleUtils.hh"

// ============================================================
// SetQuadrupoleValue
// ============================================================
/**
 * @brief Sets a specific component of a quadrupole vector in the simulation
 * statistics.
 *
 * This function allows fine-grained modification of a single vector component
 * (X, Y, or Z) for either the position or momentum vector of a quadrupole,
 * at the beginning or end of the element.
 *
 * @param stats    Reference to the `RunTallyQuadrupoles` structure containing
 * all quadrupole data.
 * @param qid      Identifier of the quadrupole (`Q1`, `Q2`, `Q3`, `Q4`).
 * @param posType  Position type: whether to modify the vector at the beginning
 * or end of the quadrupole.
 * @param vecType  Vector type: position or momentum.
 * @param axis     Component of the vector to modify (`X`, `Y`, `Z`).
 * @param value    The new value to assign to the selected component.
 */
void SetQuadrupoleValue(RunTallyQuadrupoles& stats, QuadID qid, PositionType posType,
                        VectorType vecType, Axis axis, float value)
{
  // Pointer to the selected quadrupole state
  QuadrupoleState* q = nullptr;

  // Select the quadrupole based on its ID
  switch (qid)
  {
    case QuadID::Q1:
      q = &stats.Q1;
      break;
    case QuadID::Q2:
      q = &stats.Q2;
      break;
    case QuadID::Q3:
      q = &stats.Q3;
      break;
    case QuadID::Q4:
      q = &stats.Q4;
      break;
  }

  // Pointer to the vector to modify (position or momentum)
  Vector3* vec = nullptr;

  // Select vector based on position type (begin/end) and vector type
  // (pos/momentum)
  if (posType == PositionType::Begin)
    vec = (vecType == VectorType::Position) ? &q->begin : &q->beginMomentum;
  else
    vec = (vecType == VectorType::Position) ? &q->end : &q->endMomentum;

  // Modify the specified component of the vector
  switch (axis)
  {
    case Axis::X:
      vec->x = value;
      break;
    case Axis::Y:
      vec->y = value;
      break;
    case Axis::Z:
      vec->z = value;
      break;
  }
}
