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
/// \file DetectorConstruction.cc
/// \brief Implementation of the DetectorConstruction class

// The `molcounters` example(s) are provided as part of Geant4-DNA
// and any report or published result obtained using it shall cite
// the respective Geant4-DNA collaboration publications.
//
// Author: Christian Velten (2026)
//

#include "DetectorConstruction.hh"

#include "ChemistryWorld.hh"

#include "G4Box.hh"
#include "G4Ellipsoid.hh"
#include "G4LogicalVolume.hh"
#include "G4MesoscopicMoleculeCounterScorer.hh"
#include "G4MultiFunctionalDetector.hh"
#include "G4NistManager.hh"
#include "G4Orb.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4SDManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VPhysicalVolume.hh"
#include "Randomize.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  // Water is defined from NIST material database
  auto water = G4NistManager::Instance()->FindOrBuildMaterial("G4_WATER");

  //
  // World
  //
  auto worldHL = fWorldSize / 2;
  auto solidWorld = new G4Box("World", worldHL, worldHL, worldHL);
  auto lvWorld = new G4LogicalVolume(solidWorld, water, "World");
  fpPhysWorld =
    new G4PVPlacement(nullptr, G4ThreeVector(), lvWorld, "World", nullptr, false, 0, true);

  // return the world
  return fpPhysWorld;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo.....

void DetectorConstruction::ConstructSDandField()
{
  G4SDManager::GetSDMpointer()->SetVerboseLevel(1);
  auto mfDetector = new G4MultiFunctionalDetector("mfDetector");

  // Molecule Counts (Total)
  auto pMolcounts = new G4MesoscopicMoleculeCounterScorer("MoleculeCounts", "Molecules");
  pMolcounts->AddTimeToRecord(1 * ps);
  pMolcounts->AddTimeToRecord(1 * ns);
  pMolcounts->AddTimeToRecord(10 * ns);
  pMolcounts->AddTimeToRecord(100 * ns);
  pMolcounts->AddTimeToRecord(1 * us);
  pMolcounts->AddTimeToRecord(2 * us);
  pMolcounts->AddTimeToRecord(5 * us);
  pMolcounts->AddTimeToRecord(10 * us);
  pMolcounts->AddTimeToRecord(100 * us);
  pMolcounts->AddTimeToRecord(1 * s);
  mfDetector->RegisterPrimitive(pMolcounts);

  G4SDManager::GetSDMpointer()->AddNewDetector(mfDetector);
  SetSensitiveDetector(fpPhysWorld->GetName(), mfDetector);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
