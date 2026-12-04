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
 * @file ActionInitialization.cc
 * @brief Implementation of the ActionInitialization class for the ML_LWFA
 * simulation.
 *
 * This file defines the ActionInitialization class, which is
 * responsible for setting up all user actions required for a Geant4 simulation
 * of the ML_LWFA. It manages the creation and assignment of the
 * following actions:
 *   - Primary generator action
 *   - Run action
 *   - Event action
 *   - Stepping action
 *
 * In multithreaded mode, this class also defines master-thread-specific actions
 * such as RunAction. It stores configuration parameters such as the number of
 * events, number of threads, and output suffix, and provides access to the
 * simulation geometry.
 *
 * This class inherits from G4VUserActionInitialization and overrides Build()
 * and BuildForMaster() to provide thread-aware initialization of user actions.
 *
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @author Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "ActionInitialization.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @brief Constructor for ActionInitialization class
 * @param suff Suffix string to append to output files
 * @param N Number of events to generate
 * @param geometry Pointer to the simulation geometry
 */
ActionInitialization::ActionInitialization(const char* suff, size_t N,
                                           DetectorConstruction* geometry)
  : G4VUserActionInitialization(), fGeometry(geometry), suffixe(suff), NEventsGenerated(N)
{}
/**
 * @brief Build actions for the master thread
 *
 * This function is called in multithreaded mode to define actions
 * that are executed only in the master thread, such as RunAction.
 */
void ActionInitialization::BuildForMaster() const
{
  SetUserAction(new RunAction(suffixe, NEventsGenerated));
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @brief Build actions for worker threads or single-threaded runs
 *
 * This function creates and assigns all user actions required for the
 * simulation:
 * - PrimaryGeneratorAction
 * - RunAction
 * - EventAction
 * - SteppingAction
 */
void ActionInitialization::Build() const
{
  // Create primary generator action
  auto* generator = new PrimaryGeneratorAction();

  // Create run action
  auto* runAction = new RunAction(suffixe, NEventsGenerated);

  // Create event action
  auto* eventAction = new EventAction(suffixe, runAction);

  // Provide the run action with pointers to the primary generator and geometry
  runAction->SetPrimaryGenerator(generator);
  runAction->SetGeometry(fGeometry);

  // Assign user actions to the simulation
  SetUserAction(generator);
  SetUserAction(runAction);
  SetUserAction(eventAction);
  SetUserAction(new SteppingAction());
}
