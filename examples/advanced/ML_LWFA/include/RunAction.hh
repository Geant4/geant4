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

#ifndef RUNACTION_HH
#define RUNACTION_HH

/**
 * @class RunAction
 * @brief Defines the run-level actions and statistics handling for the ML_LWFA
 * simulation.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

// Include base classes and Geant4 utilities
#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "TBranch.h"
#include "TFile.h"
#include "TTree.h"

#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4UImanager.hh"
#include "G4UserRunAction.hh"
#include "G4VVisManager.hh"

#include <mutex>

// Forward declarations
class PrimaryGeneratorAction;
class DetectorConstruction;

/**
 * @struct RunTallyGlobalInput
 * @brief Stores configuration parameters and beamline settings for a simulation
 * run.
 */
struct RunTallyGlobalInput
{
    // --- General run settings ---
    G4int NEvents = 0;
    G4int Display_Dump = 0;
    G4int Display_Collimators = 0;
    G4int Display_Quadrupoles = 0;

    // --- Physical parameters ---
    float Xoff = 0.0;
    float p = 0.0;
    float cN2 = 0.0;
    float A0 = 0.0;
    float Ekin = 0.0;
    float dEkin = 0.0;
    float Q = 0.0;
    float epsb = 0.0;
    float Q1_Grad = 0.0;
    float Q2_Grad = 0.0;
    float Q3_Grad = 0.0;
    float Q4_Grad = 0.0;
    float Q1_Length = 0.0;
    float Q2_Length = 0.0;
    float Q3_Length = 0.0;
    float Q4_Length = 0.0;
    float SourceQ1Distance = 0.0;
    float Q1Q2Distance = 0.0;
    float Q2Q3Distance = 0.0;
    float Q3Q4Distance = 0.0;
    float B_Dipole = 0.0;

    /**
     * @brief Populate structure from generator and geometry settings.
     * @param gen Pointer to primary generator
     * @param geo Pointer to geometry construction
     * @param nEvents Number of events to simulate
     */
    void FillFrom(const PrimaryGeneratorAction* gen, const DetectorConstruction* geo,
                  G4int nEvents);
};

/**
 * @class RunAction
 * @brief Manages run-level actions, statistics, and ROOT output.
 */
class RunAction : public G4UserRunAction
{
  public:
    /**
     * @brief Constructor
     * @param fileName Base name for ROOT output file
     * @param nEventsGenerated Number of events to process
     */
    RunAction(const char* fileName, size_t nEventsGenerated);

    /// @brief Destructor
    ~RunAction() override = default;

    /// Called at the start of each run
    void BeginOfRunAction(const G4Run* run) override;

    /// Called at the end of each run
    void EndOfRunAction(const G4Run* run) override;

    /// Generic template to update cumulative statistics in a ROOT tree
    template<typename T>
    static void UpdateStatistics(T& stats, const T& newStats, TTree* tree);

    // --- Specific statistics update methods ---
    void UpdateStatisticsGlobalInput(RunTallyGlobalInput);
    void UpdateStatisticsInput(RunTallyInput);
    void UpdateStatisticsQuadrupoles(RunTallyQuadrupoles);
    void UpdateStatisticsHorizontalColl(RunTallyCollimators);
    void UpdateStatisticsVerticalColl(RunTallyCollimators);
    void UpdateStatisticsBSYAG(RunTallyYAG);
    void UpdateStatisticsBSPECYAG(RunTallyYAG);

    /// Set the primary generator reference
    void SetPrimaryGenerator(PrimaryGeneratorAction* gen);

    /// Set the geometry reference
    void SetGeometry(DetectorConstruction* geom);

  protected:
    PrimaryGeneratorAction* fPrimaryGenerator = nullptr;  ///< Primary generator reference
    DetectorConstruction* fGeometry = nullptr;  ///< Geometry reference

  private:
    // --- Output configuration ---
    G4String suffixe;  ///< File suffix for ROOT outputs
    G4String fileName;  ///< Base file name for ROOT outputs

    // --- Stored run statistics ---
    RunTallyGlobalInput StatsGlobalInput;
    RunTallyInput StatsInput;
    RunTallyQuadrupoles StatsQuadrupoles;
    RunTallyCollimators StatsHorizontalColl;
    RunTallyCollimators StatsVerticalColl;
    RunTallyYAG StatsBSYAG;
    RunTallyYAG StatsBSPECYAG;

    size_t NEventsGenerated;  ///< Number of events generated in the run

    // --- ROOT file and trees ---
    TFile* f = nullptr;
    TTree* Tree_GlobalInput = nullptr;
    TTree* Tree_Input = nullptr;
    TTree* Tree_Quadrupoles = nullptr;
    TTree* Tree_HorizontalColl = nullptr;
    TTree* Tree_VerticalColl = nullptr;
    TTree* Tree_BSYAG = nullptr;
    TTree* Tree_BSPECYAG = nullptr;

    // --- Thread-safety ---
    static G4Mutex fileMutex;
};

#endif  // RUNACTION_HH
