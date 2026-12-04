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

#ifndef GEOMETRY_HH
#define GEOMETRY_HH

/**
 * @class Geometry
 * @brief Definition of the Geometry class for the ML_LWFA project.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 *
 * This class provides methods to construct and retrieve different detector
 * and beamline components (volumes, chambers, quadrupoles) used in the
 * Geant4 simulation of the ML_LWFA experiment.
 */

#include "G4Box.hh"
#include "G4GDMLParser.hh"
#include "G4NistManager.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4UnitsTable.hh"

class GeometryConstruction;

/**
 * @class Geometry
 * @brief Provides methods to create, retrieve, and manage geometry volumes.
 *
 * The Geometry class is responsible for constructing and managing Geant4
 * geometrical objects such as quadrupoles, diagnostic chambers, and
 * GDML-defined volumes. It also provides cleanup functions for memory
 * management.
 */
class Geometry
{
  public:
    Geometry() = default;

    ~Geometry() = default;

    /**
     * @brief Load and retrieve a GDML-defined volume.
     * @param fileName Path to the GDML file.
     * @param volumeName Name of the volume to retrieve.
     * @param material Material to assign to the volume.
     * @return Pointer to the created G4LogicalVolume.
     */
    G4LogicalVolume* GetGDMLVolume(G4String fileName, const char* volumeName, G4Material* material);

    /**
     * @brief Create a collimator volume.
     * @param name Name of the volume.
     * @return Pointer to the created G4LogicalVolume.
     */
    G4LogicalVolume* GetCollimatorVolume(G4String name);

    /**
     * @brief Create a quadrupole magnet volume.
     * @param name Name of the quadrupole volume.
     * @param dx dx length.
     * @param dy dy length.
     * @param dz dz length.
     * @return Pointer to the created G4LogicalVolume.
     */
    G4LogicalVolume* GetQuadrupoleVolume(G4String name, G4double dx, G4double dy, G4double sz);

    /**
     * @brief Create a Lead Plate volume for Dump section.
     * @param name Name of the quadrupole volume.
     * @param dx dx length.
     * @param dy dy length.
     * @param dz dz length.
     * @return Pointer to the created G4LogicalVolume.
     */
    G4LogicalVolume* GetLeadPlateVolume(G4String name, G4double dx, G4double dy, G4double sz);

    /**
     * @brief Create a diagnostic chamber volume (simplified).
     * @return Pointer to the created G4LogicalVolume.
     */
    G4LogicalVolume* GetFakeDiagsChamber();
};

#endif
