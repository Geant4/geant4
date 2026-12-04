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
 * @file Geometry.cc
 * @brief Implementation of the Geometry class for the ML_LWFA project.
 *
 * This file implements the methods defined in Geometry.hh to
 * construct and retrieve Geant4 geometry volumes used in the ML_LWFA simulation
 * framework. It provides functions to:
 *   - Load GDML-defined volumes and assign materials.
 *   - Create simplified quadrupole magnets as box volumes with vacuum material.
 *   - Construct diagnostic chambers using subtraction of cylindrical volumes.
 *
 * The Geometry class acts as a utility for building and managing
 * logical volumes in Geant4 simulations, facilitating the definition
 * of both realistic and simplified detector components.
 *
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @author Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "Geometry.hh"

/**
 * @brief Load and retrieve a GDML-defined volume.
 *
 * This method uses a GDML parser to read a geometry description from a GDML
 * file, retrieve the specified volume, and assign it the provided material.
 *
 * @param path Path to the GDML file.
 * @param VName Name of the volume inside the GDML file.
 * @param material Material to assign to the retrieved logical volume.
 * @return Pointer to the created G4LogicalVolume.
 */
G4LogicalVolume* Geometry::GetGDMLVolume(G4String path, const char* VName, G4Material* material)
{
  G4GDMLParser parser;
  // Create tessellated volume of the requested component
  parser.Read(path, false);
  G4LogicalVolume* LogicalVolume = parser.GetVolume(G4String(VName));
  LogicalVolume->SetMaterial(material);

  return LogicalVolume;
}

/**
 * @brief Load and retrieve a Fake Collimator volume.
 *
 * Constructs a simple box volume with the given dimensions and assigns it a
 * material. Dimensions and material will be modified after in
 * GeometryConstruction
 *
 * @param name Name of the volume.
 * @return Pointer to the created G4LogicalVolume.
 */
G4LogicalVolume* Geometry::GetCollimatorVolume(G4String name)
{
  auto* material = G4NistManager::Instance()->FindOrBuildMaterial("G4_Al");

  auto* box = new G4Box("Box",  // its name
                        10 * mm, 10 * mm, 10 * mm);  // its size

  return new G4LogicalVolume(box, material, name, 0, 0, 0);
}

/**
 * @brief Create a quadrupole magnet volume.
 *
 * Constructs a simple box volume with the given dimensions and assigns it a
 * vacuum material.
 *
 * @param name Name of the quadrupole logical volume.
 * @param dx Size of the box along the X-axis [mm].
 * @param dy Size of the box along the Y-axis [mm].
 * @param dz Size of the box along the Z-axis [mm].
 * @return Pointer to the created G4LogicalVolume.
 */
G4LogicalVolume* Geometry::GetQuadrupoleVolume(G4String name, G4double dx, G4double dy, G4double dz)
{
  auto* material = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");

  auto* box = new G4Box("Box", dx / 2 * CLHEP::mm, dy / 2 * CLHEP::mm, dz / 2 * CLHEP::mm);

  return new G4LogicalVolume(box, material, name, 0, 0, 0);
  ;
}

/**
 * @brief Create a Lead Plate volume for Dump section.
 *
 * Constructs a simple box volume with the given dimensions and assigns it a
 * Lead material.
 *
 * @param name Name of the quadrupole logical volume.
 * @param dx Size of the box along the X-axis [mm].
 * @param dy Size of the box along the Y-axis [mm].
 * @param dz Size of the box along the Z-axis [mm].
 * @return Pointer to the created G4LogicalVolume.
 */
G4LogicalVolume* Geometry::GetLeadPlateVolume(G4String name, G4double dx, G4double dy, G4double dz)
{
  auto* material = G4NistManager::Instance()->FindOrBuildMaterial("G4_Pb");

  auto* box = new G4Box("Box", dx / 2 * CLHEP::mm, dy / 2 * CLHEP::mm, dz / 2 * CLHEP::mm);

  return new G4LogicalVolume(box, material, name, 0, 0, 0);
  ;
}

/**
 * @brief Create a simplified diagnostic chamber volume.
 *
 * This method constructs a cylindrical chamber by subtracting two tubular
 * volumes, representing the diagnostic chamber. The material used is aluminum.
 *
 * @return Pointer to the created G4LogicalVolume.
 */
G4LogicalVolume* Geometry::GetFakeDiagsChamber()
{
  auto* material = G4NistManager::Instance()->FindOrBuildMaterial("G4_Al");

  G4RotationMatrix Rotate;
  Rotate.rotateX(90 * deg);

  // Outer tube
  auto* Tubs1 =
    new G4Tubs("Tubs1", 156 * CLHEP::mm, 159 * CLHEP::mm, 220 * CLHEP::mm, 0, 360 * deg);

  // Inner hole
  auto* Tubs2 = new G4Tubs("Tubs2", 0 * CLHEP::mm, 22 * CLHEP::mm, 200 * CLHEP::mm, 0, 360 * deg);

  // Subtract inner tube from outer tube to form chamber
  auto* Tubs_subs = new G4SubtractionSolid("Tubs_subs", Tubs1, Tubs2,
                                           G4Transform3D(Rotate, G4ThreeVector(0, 0, 0. - 150)));

  return new G4LogicalVolume(Tubs_subs, material, "FakeDiagsChamber", 0, 0, 0);
}
