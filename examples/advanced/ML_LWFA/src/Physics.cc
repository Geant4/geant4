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
 * @file Physics.cc
 * @brief Implementation of the Physics custom physics list.
 *
 * This file implements the `Physics` class, a custom physics list
 * derived from Geant4's `G4VModularPhysicsList`. It defines the set of physics
 * processes to be used in the ML_LWFA simulation, tailored for both
 * electromagnetic and hadronic interactions, including ions, neutrons, and
 * radioactive decays.
 *
 * The physics list includes:
 *  - High-precision hadronic elastic and inelastic processes (neutrons and
 * ions)
 *  - Ion-specific elastic and inelastic physics
 *  - Stopping physics for particles coming to rest
 *  - Gamma-nuclear interactions
 *  - Electromagnetic physics with high-precision settings
 *  - Decay and radioactive decay processes
 *
 * The class also configures the nuclide table to store unstable isotopes with
 * half-lives above a threshold and sets default production cuts for secondary
 * particles.
 *
 * Usage:
 *  - Instantiate `Physics` and set it as the physics list in
 *    the Geant4 run manager.
 *
 * @note The constructor automatically registers all physics modules.
 *
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @author Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "Physics.hh"

#include "G4DecayPhysics.hh"
#include "G4EmExtraPhysics.hh"
#include "G4EmStandardPhysics_option3.hh"
#include "G4HadronElasticPhysicsHP.hh"
#include "G4HadronElasticPhysicsXS.hh"
#include "G4HadronInelasticQBBC.hh"
#include "G4HadronPhysicsFTFP_BERT_HP.hh"
#include "G4HadronPhysicsINCLXX.hh"
#include "G4HadronPhysicsQGSP_BIC_HP.hh"
#include "G4IonElasticPhysics.hh"
#include "G4IonINCLXXPhysics.hh"
#include "G4IonPhysicsXS.hh"
#include "G4RadioactiveDecayPhysics.hh"
#include "G4StoppingPhysics.hh"

// ============================================================
// Constructor
// ============================================================
/**
 * @brief Constructs the custom physics list and registers the desired physics
 * modules.
 *
 * The constructor:
 *  - Sets the verbosity level for physics processes.
 *  - Configures the nuclide table for radioactive decay handling.
 *  - Registers high-precision hadronic physics for neutrons and ions.
 *  - Adds electromagnetic physics with high-accuracy settings.
 *  - Includes decay and radioactive decay processes.
 */
Physics::Physics()
{
  // Verbosity level for physics processes
  G4int verb = 1;
  SetVerboseLevel(verb);

  // --- Nuclide Table configuration ---
  // Set half-life threshold to 1 ns for storing unstable isotopes
  const G4double meanLife = 1 * CLHEP::nanosecond;
  const G4double halfLife = meanLife * std::log(2);
  G4NuclideTable::GetInstance()->SetThresholdOfHalfLife(halfLife);

  // =============================
  // Physics Modules Registration
  // =============================

  // --- Hadron Elastic Scattering ---
  RegisterPhysics(new G4HadronElasticPhysicsHP(
    verb));  ///< High-precision elastic scattering for low-energy neutrons

  // --- Hadron Inelastic Physics ---
  RegisterPhysics(
    new G4HadronPhysicsQGSP_BIC_HP(verb));  ///< Binary Cascade model + HP neutron model

  // --- Ion Elastic Scattering ---
  RegisterPhysics(new G4IonElasticPhysics(verb));

  // --- Ion Inelastic Physics ---
  RegisterPhysics(new G4IonPhysicsXS(verb));  ///< Uses cross-section data for ion interactions

  // --- Stopping Physics ---
  RegisterPhysics(new G4StoppingPhysics(verb));  ///< Handles particles coming to rest

  // --- Gamma-Nuclear Physics ---
  RegisterPhysics(new G4EmExtraPhysics());  ///< Includes gamma-nuclear interactions

  // --- Electromagnetic Physics ---
  RegisterPhysics(new G4EmStandardPhysics_option3());  ///< High-precision EM physics

  // --- Decay Processes ---
  RegisterPhysics(new G4DecayPhysics());

  // --- Radioactive Decay ---
  RegisterPhysics(new G4RadioactiveDecayPhysics());
}
