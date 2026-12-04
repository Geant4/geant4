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
/// \file RunAction.cc
/// \brief Implementation of the RunAction class

// The `molcounters` example(s) are provided as part of Geant4-DNA
// and any report or published result obtained using it shall cite
// the respective Geant4-DNA collaboration publications.
//
// Author: Christian Velten (2026)
//

#include "RunAction.hh"

#include "G4DNAChemistryManager.hh"
#include "G4DNAEventScheduler.hh"
#include "G4MesoscopicMoleculeCounter.hh"
#include "G4MoleculeCounterManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RunAction::BeginOfRunAction(const G4Run* run)
{
  // ensure that the chemistry is notified!
  if (G4DNAChemistryManager::GetInstanceIfExists() != nullptr)
    G4DNAChemistryManager::GetInstanceIfExists()->BeginOfRunAction(run);

  // do your own stuff for an event here

  G4cout << "### Run " << run->GetRunID() << " starts." << G4endl;
  G4RunManager::GetRunManager()->SetRandomNumberStore(false);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RunAction::EndOfRunAction(const G4Run* run)
{
  // ensure that the chemistry is notified!
  if (G4DNAChemistryManager::GetInstanceIfExists() != nullptr)
    G4DNAChemistryManager::GetInstanceIfExists()->EndOfRunAction(run);

  // do your own stuff for an event here

  G4int nofEvents = run->GetNumberOfEvent();
  if (nofEvents == 0) return;

  if (G4Threading::IsMasterThread())
    G4cout << "End of Global Run totaling nEvents = " << nofEvents << G4endl;
  else
    G4cout << "End of Local Run with nEvents = " << nofEvents << G4endl;

  if (G4Threading::IsMasterThread())
  {
    auto counters = G4MoleculeCounterManager::Instance()->GetMoleculeCounters("SpatialMolecules");
    if (counters.size() == 0)
      G4Exception(
        "RunAction::EndOfRunAction", "RunAction", FatalException,
        "The counter `Molecules` is not registered. Did someone tamper with this example?");
    auto counter = dynamic_cast<const G4MesoscopicMoleculeCounter*>(*counters.begin());

    counter->Dump();
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void RunAction::SetEventScheduler(G4DNAEventScheduler* pEventScheduler)
{
  fpEventScheduler = pEventScheduler;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
