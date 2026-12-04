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
 * @file MagneticField.cc
 * @brief Implementation of the MagneticField class and related
 * fit functions.
 *
 * This file implements the MagneticField class, providing
 * magnetic field definitions for the ML_LWFA simulation, including:
 *  - Dipole field (constant or mapped)
 *  - Quadrupole field contributions
 *
 * The class provides methods to:
 *  - Compute the magnetic field at any point in space.
 *  - Set or retrieve quadrupole gradients, lengths, and drift distances.
 *  - Configure a constant dipole field.
 *
 * Magnetic field computation:
 *  - Uses dipole field.
 *  - Adds quadrupole contributions according to the configured gradients,
 * lengths, and drifts.
 *
 * This implementation is compatible with Geant4 and CLHEP units.
 *
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @author Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "MagneticField.hh"

#include "TMath.h"

//--------------------------------------
// Magnetic Field Methods
//--------------------------------------

/**
 * @brief Compute the magnetic field at a given point.
 *
 * Computes dipole and quadrupole contributions based on current configuration.
 *
 * @param point Array [x,y,z,t] with position and time
 * @param bField Output array [Bx,By,Bz]
 */
void MagneticField::GetFieldValue(const G4double point[4], G4double* bField) const
{
  const G4double posX = point[0];
  const G4double posY = point[1];
  const G4double posZ = point[2];

  InitializeFieldToZero(bField);

  bField[0] = CalculateConstantDipoleField(posY, posZ);

  if (InQuadrupoleRange(posX, posZ))
  {
    ApplyQuadrupoleContributions(posY, posX, posZ, bField);
  }
}

/**
 * @brief Initialization of B-Field.
 * @param bField Ouput array [Bx,By,Bz]
 */
void MagneticField::InitializeFieldToZero(G4double* bField)
{
  bField[0] = bField[1] = bField[2] = 0.;
}

/**
 * @brief Calculation B-Field Value for ConstantDipoleField case.
 * @param posY Position Y of the particle
 * @param posZ Position Z of the particle
 */
G4double MagneticField::CalculateConstantDipoleField(G4double posY, G4double posZ) const
{
  auto ConstantS = [](G4double z) {
    return (z > 3270 && z < 3599) ? 1.0 : 0.0;
  };
  auto ConstantY = [](G4double y) {
    return (y > -150 && y < 150) ? 1.0 : 0.0;
  };

  return -ConstantDipoleBField * ConstantS(posY) * ConstantY(posZ);
}

/**
 * @brief Check if the particle is inside the quadrupole volume influence.
 * @param posX Position X of the particle
 * @param posZ Position Z of the particle
 */
bool MagneticField::InQuadrupoleRange(const G4double posX, const G4double posZ)
{
  return (posX > -20 && posX < 20 && posZ > -20 && posZ < 20);
}

/**
 * @brief Access to Qi begin position.
 * @param index index of the quadrupole
 */
G4double MagneticField::GetQuadrupoleBegin(const int index) const
{
  G4double begin = 0.0;
  for (G4int i = 0; i < index; ++i)
  {
    begin += qdrift[i] + qlength[i];
  }
  begin += qdrift[index];  // drift before the quadrupôle i
  return begin;
}

/**
 * @brief Application of the quadrupole contribution BField on the particle.
 * @param posX Position X of the particle
 * @param posY Position Y of the particle
 * @param posZ Position Z of the particle
 * @param bField Ouput array [Bx,By,Bz]
 */
void MagneticField::ApplyQuadrupoleContributions(G4double posY, G4double posX, G4double posZ,
                                                 G4double* bField) const
{
  for (G4int i = 0; i < 4; ++i)
  {
    const G4double Q_begin = GetQuadrupoleBegin(i);
    const G4double Q_end = Q_begin + qlength[i];

    if (posY > Q_begin && posY < Q_end)
    {
      bField[0] = gradients[i] * (posZ * CLHEP::mm);
      bField[2] = -gradients[i] * (posX * CLHEP::mm);
    }
  }
}

//--------------------------------------
// Setter and Getter Methods
//--------------------------------------

/**
 * @brief Set the constant dipole field.
 * @param fieldValue Dipole field in tesla
 */
void MagneticField::SetDipoleField(G4double fieldValue)
{
  ConstantDipoleBField = fieldValue;
  G4cout << "Dipole Field = " << ConstantDipoleBField / CLHEP::tesla << " tesla" << G4endl;
}

/**
 * @brief Set gradient of a quadrupole.
 * @param index Quadrupole index (0-based)
 * @param gradient Gradient in tesla/m
 */
void MagneticField::SetGradient(size_t index, G4double gradient)
{
  if (index < NumQuadrupoles)
  {
    gradients[index] = gradient;
    G4cout << "SET Q" << index + 1 << " Gradient : " << gradient / CLHEP::tesla * CLHEP::m
           << " tesla/m" << G4endl;
  }
}

/**
 * @brief Get gradient of a quadrupole.
 * @param index Quadrupole index (0-based)
 * @return Gradient in tesla/m
 */
G4double MagneticField::GetGradient(size_t index) const
{
  if (index < NumQuadrupoles)
    return gradients[index];
  else
  {
    G4cerr << "Error: Invalid quadrupole index " << index << G4endl;
    return 0.0;
  }
}

/**
 * @brief Set the length of a quadrupole.
 * @param index Quadrupole index (0-based)
 * @param length Length in meters
 */
void MagneticField::SetQLength(size_t index, G4double length)
{
  if (index < NumQuadrupoles)
  {
    qlength[index] = length;
    G4cout << "SET QLength" << index + 1 << " Length : " << length / CLHEP::mm << " mm" << G4endl;
  }
}

/**
 * @brief Get the length of a quadrupole.
 * @param index Quadrupole index (0-based)
 * @return Length in meters
 */
G4double MagneticField::GetQLength(size_t index) const
{
  if (index < NumQuadrupoles)
    return qlength[index];
  else
  {
    G4cerr << "Error: Invalid quadrupole index " << index << G4endl;
    return 0.0;
  }
}

/**
 * @brief Set drift distance before a quadrupole.
 * @param index Quadrupole index (0-based)
 * @param drift Drift distance in meters
 */
void MagneticField::SetQDrift(size_t index, G4double drift)
{
  if (index < NumQuadrupoles)
  {
    qdrift[index] = drift;
    G4cout << "SET QDrift" << index + 1 << " Length : " << drift / CLHEP::mm << " mm" << G4endl;
  }
}

/**
 * @brief Get drift distance before a quadrupole.
 * @param index Quadrupole index (0-based)
 * @return Drift distance in meters
 */
G4double MagneticField::GetQDrift(size_t index) const
{
  if (index < NumQuadrupoles)
    return qdrift[index];
  else
  {
    G4cerr << "Error: Invalid quadrupole index " << index << G4endl;
    return 0.0;
  }
}
