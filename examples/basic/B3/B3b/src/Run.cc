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
/// \file Run.cc
/// \brief Implementation of the B3b::Run class

#include "Run.hh"

#include "G4Event.hh"
#include "G4HCofThisEvent.hh"
#include "G4RunManager.hh"
#include "G4SDManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4THitsMap.hh"

namespace B3b
{

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void Run::RecordEvent(const G4Event* event)
{
  // Count events also when all sensitive detectors are inactive.
  G4Run::RecordEvent(event);
  if (fCrystalHCID < 0)
  {
    fCrystalHCID = G4SDManager::GetSDMpointer()->GetCollectionID("crystal/edep");
    // G4cout << " fCrystalHCID: " << fCrystalHCID << G4endl;
  }

  if (fPatientHCID < 0)
  {
    fPatientHCID = G4SDManager::GetSDMpointer()->GetCollectionID("patient/dose");
    // G4cout << " fPatientHCID: " << fPatientHCID << G4endl;
  }

  G4int evtNb = event->GetEventID();

  if (evtNb % fPrintModulo == 0)
  {
    G4cout << G4endl << "---> end of event: " << evtNb << G4endl;
  }

  // Hits collections
  //
  G4HCofThisEvent* HCE = event->GetHCofThisEvent();
  if (!HCE) return;

  // Energy in crystals : identify 'good events'
  //
  const G4double eThreshold = 500 * keV;
  G4int nbOfFired = 0;

  auto evtMap = static_cast<G4THitsMap<G4double>*>(HCE->GetHC(fCrystalHCID));

  if (evtMap)
  {
    for (auto& mapElement : (*evtMap->GetMap()))
    {
      auto edep = *(mapElement.second);
      if (edep > eThreshold) nbOfFired++;
      // auto copyNb  = mapElement.first;
      // G4cout << "\n  cryst" << copyNb << ": " << edep/keV << " keV ";
    }
  }
  if (nbOfFired == 2) fGoodEvents++;

  // Dose deposit in patient
  //
  G4double dose = 0.;

  evtMap = static_cast<G4THitsMap<G4double>*>(HCE->GetHC(fPatientHCID));

  if (evtMap)
  {
    for (auto& mapElement : (*evtMap->GetMap()))
    {
      dose += *(mapElement.second);
      // auto copyNb  = mapElement.first;
      // G4cout << "\n  patient" << copyNb << ": " << G4BestUnit(dose,"Dose");
    }
  }
  fSumDose += dose;
  fStatDose += dose;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void Run::Merge(const G4Run* run)
{
  const Run* localRun = static_cast<const Run*>(run);
  fGoodEvents += localRun->fGoodEvents;
  fSumDose += localRun->fSumDose;
  fStatDose += localRun->fStatDose;
  G4Run::Merge(run);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

}  // namespace B3b
