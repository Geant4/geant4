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

#ifndef QUADRUPOLEUTILS_HH
#define QUADRUPOLEUTILS_HH

/**
 * @class QuadrupoleUtils
 * @brief Data structures and utilities for managing quadrupole magnet
 * simulation results.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

// Simple 3D vector structure to store x, y, z components
struct Vector3
{
    float x, y, z;
};

// Structure representing the state of a single quadrupole
// It stores the position and momentum vectors at both the beginning and end of
// the quadrupole
struct QuadrupoleState
{
    Vector3 begin;  // Position at the beginning of the quadrupole
    Vector3 end;  // Position at the end of the quadrupole
    Vector3 beginMomentum;  // Momentum at the beginning
    Vector3 endMomentum;  // Momentum at the end
};

// Structure storing all quadrupoles in a run, plus additional statistics like
// energy
struct RunTallyQuadrupoles
{
    QuadrupoleState Q1;
    QuadrupoleState Q2;
    QuadrupoleState Q3;
    QuadrupoleState Q4;
    float energy;  // Total energy of the system/run
};

// Enumeration to identify each quadrupole
enum class QuadID
{
  Q1 = 1,
  Q2,
  Q3,
  Q4
};

// Enumeration to specify whether we are referring to the beginning or end of a
// quadrupole
enum class PositionType
{
  Begin,
  End
};

// Enumeration to select between position vector or momentum vector
enum class VectorType
{
  Position,
  Momentum
};

// Enumeration to select a vector component
enum class Axis
{
  X,
  Y,
  Z
};

// Function declaration for setting a specific component of a quadrupole vector
// Implementation is in QuadrupoleUtils.cc
void SetQuadrupoleValue(RunTallyQuadrupoles& stats, QuadID qid, PositionType posType,
                        VectorType vecType, Axis axis, float value);

#endif
