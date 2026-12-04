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

#ifndef STEPPINGACTION_HH
#define STEPPINGACTION_HH

/**
 * @class SteppingAction
 * @brief Implements the Geant4 stepping action for the ML_LWFA project.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "QuadrupoleUtils.hh"
#include "RunAction.hh"

#include "G4GenericMessenger.hh"
#include "G4UserSteppingAction.hh"

class SteppingAction : public G4UserSteppingAction
{
  public:
    /**
     * @brief Constructor.
     *
     * Initializes the stepping action and messenger.
     */
    SteppingAction();

    /**
     * @brief Destructor.
     */
    ~SteppingAction() override;

    /**
     * @brief Store the initial particle information at the beginning of an event.
     *
     * @param evtac Pointer to the event action where data will be stored.
     */
    void SetInputInformations(EventAction* evtac) const;

    /**
     * @brief Store quadrupole crossing information.
     *
     * @param evtac Pointer to the event action.
     * @param quad Identifier of the quadrupole.
     * @param posType Position type (pre-step or post-step).
     */
    void SetQuadrupoleInformation(EventAction* evtac, QuadID quad, PositionType posType) const;

    /**
     * @brief Stepping action executed at each Geant4 step.
     *
     * Extracts step information (positions, momenta, energy deposition, etc.)
     * and stores it for later analysis. Also manages collimator updates.
     *
     * @param step Current Geant4 step.
     */
    void UserSteppingAction(const G4Step* step) override;

  private:
    /**
     * @struct StepPoint
     * @brief Helper structure to store spatial and momentum coordinates of a
     * step.
     */
    struct StepPoint
    {
        G4double x = 0.0;  ///< X position [mm]
        G4double y = 0.0;  ///< Y position [mm]
        G4double z = 0.0;  ///< Z position [mm]
        G4double px = 0.0;  ///< X component of momentum direction
        G4double py = 0.0;  ///< Y component of momentum direction
        G4double pz = 0.0;  ///< Z component of momentum direction
    };

    // --- Configuration & control ---
    G4GenericMessenger* sMessenger = nullptr;  ///< Command messenger for UI interaction
    G4bool TrackingStatus = true;  ///< Enable/disable general tracking
    G4bool TrackingStatusCollimators = true;  ///< Enable/disable collimator tracking

    // --- Track information ---
    G4Track* theTrack = nullptr;  ///< Pointer to the current track
    G4String particleName;  ///< Particle name
    G4int particleID = 0;  ///< PDG particle ID
    G4int parentID = 0;  ///< Parent track ID
    G4int trackID = 0;  ///< Current track ID
    G4int stepNo = 0;  ///< Step number in the current track
    G4String endproc;  ///< Process at track end
    G4String volumeNamePreStep;  ///< Volume name at pre-step point
    G4String volumeNamePostStep;  ///< Volume name at post-step point

    // --- Energy ---
    G4double energy = 0.0;  ///< Kinetic energy [MeV]
    G4double energyDeposited = 0.0;  ///< Deposited energy [keV]

    // --- Step coordinates ---
    StepPoint preStep;  ///< Pre-step point (position & momentum)
    StepPoint postStep;  ///< Post-step point (position & momentum)
};

#endif  // STEPPINGACTION_HH
