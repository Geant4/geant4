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
/// \file ActionInitialization.cc
/// \brief Implementation of the ActionInitialization class

// The `molcounters` example(s) are provided as part of Geant4-DNA
// and any report or published result obtained using it shall cite
// the respective Geant4-DNA collaboration publications.
//
// Author: Christian Velten (2026)
//

#include "ActionInitialization.hh"

#include "ChemistryWorld.hh"
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "StackingAction.hh"
#include "TimeStepAction.hh"

#include "G4DNAChemistryManager.hh"
#include "G4DNAScavengerMaterial.hh"
#include "G4H2O.hh"
#include "G4MesoscopicMoleculeCounter.hh"
#include "G4MoleculeCounter.hh"
#include "G4MoleculeCounterManager.hh"
#include "G4MoleculeReactionCounter.hh"
#include "G4RunManager.hh"
#include "G4Scheduler.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserTimeStepAction.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void ActionInitialization::BuildForMaster() const
{
  SetUserAction(new RunAction);
  if (G4DNAChemistryManager::IsActivated())
  {
    BuildMoleculeCounters();
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void ActionInitialization::Build() const
{
  SetUserAction(new PrimaryGeneratorAction());

  auto pRunAction = new RunAction;
  SetUserAction(pRunAction);
  SetUserAction(new EventAction);
  SetUserAction(new StackingAction);

  if (G4DNAChemistryManager::IsActivated())
  {
    G4Scheduler::Instance()->SetUserAction(new G4UserTimeStepAction);

    auto timeStepAction = new TimeStepAction(new ChemistryWorld);
    pRunAction->SetEventScheduler(timeStepAction->GetEventScheduler());
    G4Scheduler::Instance()->SetUserAction(timeStepAction);

    BuildMoleculeCounters();
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void ActionInitialization::BuildMoleculeCounters() const
{
  G4MoleculeCounterManager::Instance()->SetIsActive(true);
  G4MoleculeCounterManager::Instance()->SetVerbosity(1);
  G4MoleculeCounterManager::Instance()->SetResetCountersBeforeEvent(true);
  // use Scorer::EndOfEvent
  G4MoleculeCounterManager::Instance()->SetAccumulateCounterIntoMaster(true);
  // not required, but avoids merge ops

  {
    auto counter = std::make_unique<G4MesoscopicMoleculeCounter>("Molecules");
    counter->SetVerbose(1);
    counter->IgnoreMolecule(G4H2O::Definition());
    G4MoleculeCounterManager::Instance()->RegisterCounter(std::move(counter));
  }
  {
    auto counter = std::make_unique<G4MesoscopicMoleculeCounter>("SpatialMolecules");
    counter->SetVerbose(2);
    counter->IgnoreMolecule(G4H2O::Definition());
    counter->SetRecordMeshData(true);
    G4MoleculeCounterManager::Instance()->RegisterCounter(std::move(counter));
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
