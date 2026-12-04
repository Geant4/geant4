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

#ifndef MAGNETICFIELD_HH
#define MAGNETICFIELD_HH

/**
 * @class MagneticField
 * @brief Defines the magnetic field model for the ML_LWFA simulation.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "G4MagneticField.hh"

#include <CLHEP/Units/SystemOfUnits.h>
#include <array>

/// Number of quadrupoles in the beamline model
constexpr size_t NumQuadrupoles = 4;

/**
 * @class MagneticField
 * @brief Implements the ML_LWFA magnetic field configuration for dipole and
 * quadrupole elements.
 *
 * This class allows setting and retrieving the parameters of dipole and
 * quadrupole fields and calculates the magnetic field vector at any requested
 * point.
 */
class MagneticField : public G4MagneticField
{
  public:
    /// Constructor
    MagneticField() = default;

    /// Destructor
    ~MagneticField() = default;

    /**
     * @brief Compute the magnetic field at a given location.
     * @param point Position (and time) array [x, y, z, t] in global coordinates
     * @param bField Output array [Bx, By, Bz] to store field components in tesla
     */
    void GetFieldValue(const G4double point[4], double* bField) const override;

    /**
     * @brief Set the constant dipole magnetic field value.
     * @param val Field strength in tesla
     */
    void SetDipoleField(G4double val);

    /**
     * @brief Set the gradient of a quadrupole.
     * @param index Quadrupole index (0-based, < NumQuadrupoles)
     * @param gradient Gradient value in tesla/meter
     */
    void SetGradient(size_t index, G4double gradient);

    /**
     * @brief Get the gradient of a quadrupole.
     * @param index Quadrupole index (0-based, < NumQuadrupoles)
     * @return Gradient value in tesla/meter
     */
    G4double GetGradient(size_t index) const;

    /**
     * @brief Set the length of a quadrupole.
     * @param index Quadrupole index (0-based, < NumQuadrupoles)
     * @param length Length in mm
     */
    void SetQLength(size_t index, G4double length);

    /**
     * @brief Get the length of a quadrupole.
     * @param index Quadrupole index (0-based, < NumQuadrupoles)
     * @return Length in mm
     */
    G4double GetQLength(size_t index) const;

    /**
     * @brief Set the drift distance before a quadrupole.
     * @param index Quadrupole index (0-based, < NumQuadrupoles)
     * @param drift Distance in mm
     */
    void SetQDrift(size_t index, G4double drift);

    /**
     * @brief Get the drift distance before a quadrupole.
     * @param index Quadrupole index (0-based, < NumQuadrupoles)
     * @return Drift distance in mm
     */
    G4double GetQDrift(size_t index) const;

  private:
    /**
     * @brief Define UI commands for field configuration.
     *
     * This allows runtime changes of field parameters through the Geant4 UI.
     */
    void DefineCommands();

    /**
     * @brief Initialization of B-Field.
     * @param bField Ouput array [Bx,By,Bz]
     */
    static void InitializeFieldToZero(G4double* bField);

    /**
     * @brief Calculation B-Field Value for ConstantDipoleField case.
     * @param posY Position Y of the particle
     * @param posZ Position Z of the particle
     */
    G4double CalculateConstantDipoleField(G4double posY, G4double posZ) const;

    /**
     * @brief Check if the particle is inside the quadrupole volume influence.
     * @param posX Position X of the particle
     * @param posZ Position Z of the particle
     */
    static bool InQuadrupoleRange(G4double posX, G4double posZ);

    /**
     * @brief Application of the quadrupole contribution BField on the particle.
     * @param posX Position X of the particle
     * @param posY Position Y of the particle
     * @param posZ Position Z of the particle
     * @param bField Ouput array [Bx,By,Bz]
     */
    void ApplyQuadrupoleContributions(G4double posY, G4double posX, G4double posZ,
                                      G4double* bField) const;

    /**
     * @brief Access to Qi begin position.
     * @param index index of the quadrupole
     */
    G4double GetQuadrupoleBegin(int index) const;

    G4double ConstantDipoleBField = 0.0 * CLHEP::tesla;  ///< Constant dipole field value
    std::array<G4double, NumQuadrupoles> gradients = {};  ///< Quadrupole gradients [T/m]
    std::array<G4double, NumQuadrupoles> qlength = {};  ///< Quadrupole lengths [mm]
    std::array<G4double, NumQuadrupoles> qdrift = {};  ///< Quadrupole drifts [mm]
    std::array<G4double, NumQuadrupoles> qbegin = {};  ///< Quadrupole begin position [mm]
    std::array<G4double, NumQuadrupoles> qend = {};  ///< Quadrupole end position [mm]
    G4bool StatusMapBField = false;  ///< Mapped-field usage flag
};

#endif  // MAGNETICFIELD_HH
