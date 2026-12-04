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

#ifndef ACTIONINITIALIZATION_HH
#define ACTIONINITIALIZATION_HH

/**
 * @class ActionInitialization
 * @brief Class to initialize user actions in the ML_LWFA simulation.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 *
 * This class inherits from G4VUserActionInitialization and defines
 * actions to be performed at the start of the simulation, including
 * primary particle generation and event/run actions. It supports
 * multithreading and keeps track of simulation parameters such as
 * the number of events and thread index.
 */

#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"

#include "G4VUserActionInitialization.hh"

class DetectorConstruction;
class PrimaryGeneratorAction;

class ActionInitialization : public G4VUserActionInitialization
{
  public:
    /**
     * @brief Constructor
     * @param name Name identifier for the simulation run
     * @param nEvents Number of events to generate
     * @param nThreads Number of threads for multithreading
     * @param geometry Pointer to the geometry construction object
     */
    ActionInitialization(const char* name, size_t nEvents, DetectorConstruction* geometry);

    /// @brief Destructor
    ~ActionInitialization() override = default;

    /**
     * @brief Build actions for master thread (multithreading mode)
     *
     * In Geant4, the master thread only manages run-level actions.
     */
    virtual void BuildForMaster() const override;

    /**
     * @brief Build actions for worker threads or sequential mode
     *
     * This function sets up primary generator actions, run actions,
     * and event actions.
     */
    virtual void Build() const override;

  private:
    /// @brief Pointer to the geometry construction object
    DetectorConstruction* fGeometry;

    /// @brief Suffix used for file/output identification
    G4String suffixe;

    /// @brief Total number of events generated
    size_t NEventsGenerated;
};

#endif
