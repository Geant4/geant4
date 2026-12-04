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
 * @file EventAction.cc
 * @brief Implementation of the EventAction class for the ML_LWFA PlasmaMLP
 * simulation.
 *
 * This file defines the EventAction class, which handles
 * per-event actions in the Geant4 simulation of the ML_LWFA PlasmaMLP setup.
 *
 * The responsibilities of this class include:
 *  - Resetting all per-event statistics at the beginning of an event.
 *  - Collecting input, collimator, beam stop, YAG detector, and quadrupole
 * statistics during the event.
 *  - Passing per-event statistics to the run-level action
 * (RunAction) at the end of the event.
 *
 * The class works in conjunction with:
 *  - SteppingAction: for per-step updates within an event.
 *  - RunAction: to accumulate run-level statistics.
 *
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @author Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "EventAction.hh"  ///< Event action header

#include "RunAction.hh"  ///< Run action header (for statistics accumulation)
#include "SteppingAction.hh"  ///< Stepping action header (per-step updates)

/**
 * @brief Constructor for EventAction
 * @param suff Suffix used for naming ROOT branches or output files
 *
 * Initializes the event action and stores the provided suffix.
 */
EventAction::EventAction(const char* suff, RunAction* runAction)
  : suffixe(suff), fRunAction(runAction)
{}

/**
 * @brief Called at the beginning of each event
 * @param evt Pointer to the current G4Event
 *
 * Resets all per-event statistics and counters to initial empty states.
 * This includes:
 * - Input-related counters
 * - Horizontal and vertical collimator statistics
 * - Beam Stop (BS) and BSPEC YAG detector statistics
 * - Quadrupole statistics
 */
void EventAction::BeginOfEventAction(const G4Event*)
{
  /** Reset input statistics */
  StatsInput = {};

  /** Reset horizontal and vertical collimator statistics */
  StatsHorizontalColl = {};
  StatsVerticalColl = {};

  /** Reset Beam Stop (BS) and BSPEC YAG detector statistics */
  StatsBSYAG = {};
  StatsBSPECYAG = {};

  /** Reset Quadrupole statistics */
  StatsQuadrupoles = {};
}

/**
 * @brief Called at the end of each event
 * @param evt Pointer to the current G4Event
 *
 * Updates run-level statistics by passing the per-event data to the
 * RunAction. Only non-empty or relevant data are updated
 * for input, BS YAG, and BSPEC YAG statistics, while quadrupole and
 * collimator statistics are always updated.
 */
void EventAction::EndOfEventAction(const G4Event*)
{
  /** Get pointer to current run action via dependency injection */
  RunAction* runac = fRunAction;
  if (!runac)
  {
    G4cerr << "ERROR: fRunAction is null in EndOfEventAction!" << G4endl;
    return;
  }

  /** Update input energy statistics if valid */
  if (StatsInput.energy > 0)
  {
    runac->UpdateStatisticsInput(StatsInput);
  }

  /** Update Beam Stop YAG statistics if not empty */
  if (!StatsBSYAG.energy.empty()) runac->UpdateStatisticsBSYAG(StatsBSYAG);

  /** Update Beam Stop SPEC YAG statistics if not empty */
  if (!StatsBSPECYAG.energy.empty()) runac->UpdateStatisticsBSPECYAG(StatsBSPECYAG);

  /** Always update quadrupole and collimator statistics */
  runac->UpdateStatisticsQuadrupoles(StatsQuadrupoles);

  if (StatsHorizontalColl.GetFlag() == true)
  {
    runac->UpdateStatisticsHorizontalColl(StatsHorizontalColl);
    StatsHorizontalColl.ResetFlag();
  }

  if (StatsVerticalColl.GetFlag() == true)
  {
    runac->UpdateStatisticsVerticalColl(StatsVerticalColl);
    StatsVerticalColl.ResetFlag();
  }
}
