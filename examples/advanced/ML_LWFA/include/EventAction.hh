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

#ifndef EVENTACTION_HH
#define EVENTACTION_HH

/**
 * @class EventAction
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 * @brief Header file for event-level actions in ML-LWFA simulaitons, including
 * per-event statistics structures.
 */

class RunAction;

#include "QuadrupoleUtils.hh"
#include "TTree.h"

#include "G4String.hh"
#include "G4Types.hh"
#include "G4UserEventAction.hh"

#include <vector>

class G4Event;

/**
 * @brief Structure to store per-event input particle data
 *
 * Holds position, direction, and energy information for the particle at the
 * start of the event.
 */
struct RunTallyInput
{
    float x = 0.0;
    float xp = 0.0;
    float y = 0.0;
    float yp = 0.0;
    float z = 0.0;
    float zp = 0.0;
    float energy = 0.0;
};

/**
 * @brief Structure for collimators statistics
 *
 * Tracks interaction coordinates, energies between primary e- and collimators.
 */
struct RunTallyCollimators
{
    float x = 0.0;
    float y = 0.0;
    float z = 0.0;
    float energy = 0.0;
    G4bool flag = false;

    // Methods to set data
    void SetXInteraction(float d) { x = d; }
    void SetYInteraction(float d) { y = d; }
    void SetZInteraction(float d) { z = d; }
    void SetEnergy(float d) { energy = d; }
    void ActiveFlag() { flag = true; }
    void ResetFlag() { flag = false; }

    // Methods to access data
    float GetXInteraction() const { return x; }
    float GetYInteraction() const { return y; }
    float GetZInteraction() const { return z; }
    float GetEnergy() const { return energy; }
    G4bool GetFlag() { return flag; }
};

/**
 * @brief Structure for YAG detector statistics
 *
 * Tracks exit coordinates, particle IDs, energies, deposited energy, and flags.
 */
struct RunTallyYAG
{
    std::vector<float> x_exit;
    std::vector<float> y_exit;
    std::vector<float> z_exit;
    std::vector<int> parentID;
    std::vector<int> particleID;
    std::vector<float> energy;
    float deposited_energy = 0.0;
    std::vector<float> total_deposited_energy;
    G4bool flag = false;

    // Methods to add data
    void AddXExit(float d) { x_exit.push_back(d); }
    void AddYExit(float d) { y_exit.push_back(d); }
    void AddZExit(float d) { z_exit.push_back(d); }
    void AddParentID(G4int d) { parentID.push_back(d); }
    void AddParticleID(G4int d) { particleID.push_back(d); }
    void AddEnergy(float d) { energy.push_back(d); }
    void AddDepositedEnergy(float d) { deposited_energy += d; }
    void AddTotalDepositedEnergy(float d) { total_deposited_energy.push_back(d); }

    // Size accessors
    size_t XExitSize() const { return x_exit.size(); }
    size_t YExitSize() const { return y_exit.size(); }
    size_t ZExitSize() const { return z_exit.size(); }
    size_t ParentIDSize() const { return parentID.size(); }
    size_t ParticleIDSize() const { return particleID.size(); }
    size_t EnergySize() const { return energy.size(); }
    size_t TotalDepositedEnergySize() const { return total_deposited_energy.size(); }

    // Index accessors
    float GetXExit(size_t i) const { return x_exit.at(i); }
    float GetYExit(size_t i) const { return y_exit.at(i); }
    float GetZExit(size_t i) const { return z_exit.at(i); }
    int GetParentID(size_t i) const { return parentID.at(i); }
    int GetParticleID(size_t i) const { return particleID.at(i); }
    float GetEnergy(size_t i) const { return energy.at(i); }
    float GetTotalDepositedEnergy(size_t i) const { return total_deposited_energy.at(i); }

    // Flags
    void ActivateFlag() { flag = true; }
    void ResetFlag() { flag = false; }
    G4bool ReturnFlag() const { return flag; }

    void ResetDepositedEnergy() { deposited_energy = 0; }
    float GetDepositedEnergy() const { return deposited_energy; }
};

/**
 * @brief Event action class for ML_LWFA simulation
 *
 * Implements G4UserEventAction interface to handle per-event statistics,
 * including input particle, collimator, quadrupole, and detector data.
 */
class EventAction : public G4UserEventAction
{
  public:
    /** Constructor */
    EventAction(const char*, RunAction* runAction);

    /** Called at the beginning of each event */
    void BeginOfEventAction(const G4Event*);

    /** Called at the end of each event */
    void EndOfEventAction(const G4Event*);

    /** Setters for input particle data */
    void SetXStart(float d) { StatsInput.x = d; }
    void SetXpStart(float d) { StatsInput.xp = d; }
    void SetYStart(float d) { StatsInput.y = d; }
    void SetYpStart(float d) { StatsInput.yp = d; }
    void SetZStart(float d) { StatsInput.z = d; }
    void SetZpStart(float d) { StatsInput.zp = d; }
    void SetEnergyStart(float d) { StatsInput.energy = d; }

    /** Setter for quadrupole energy */
    void SetEnergy(float d) { StatsQuadrupoles.energy = d; }

    /** Horizontal collimator flag and energy accessors */
    RunTallyCollimators& GetStatsHorizontalColl() { return StatsHorizontalColl; }

    /** Vertical collimator flag and energy accessors */
    RunTallyCollimators& GetStatsVerticalColl() { return StatsVerticalColl; }

    /** Accessors for quadrupole statistics */
    RunTallyQuadrupoles& GetStatsQuadrupoles() { return StatsQuadrupoles; }

    /** Accessors for generic detector statistics */
    RunTallyCollimators& GetVerticalCollimators() { return StatsVerticalColl; }
    RunTallyCollimators& GetHorizontalCollimators() { return StatsHorizontalColl; }

    /** Accessors for generic detector statistics */
    RunTallyYAG& GetBSYAG() { return StatsBSYAG; }
    RunTallyYAG& GetBSPECYAG() { return StatsBSPECYAG; }

  private:
    RunTallyInput StatsInput;  ///< Input particle statistics
    RunTallyQuadrupoles StatsQuadrupoles;  ///< Quadrupole statistics
    RunTallyCollimators StatsHorizontalColl;  ///< Horizontal collimator statistics
    RunTallyCollimators StatsVerticalColl;  ///< Vertical collimator statistics
    RunTallyYAG StatsBSYAG;  ///< Beam Stop YAG detector statistics
    RunTallyYAG StatsBSPECYAG;  ///< Beam Stop SPEC YAG detector statistics
    G4String suffixe;  ///< Suffix for output naming
    RunAction* fRunAction = nullptr;  ///< Pointer to run action
};

#endif
