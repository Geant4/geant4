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
 * @file PrimaryGeneratorAction.cc
 * @brief Implementation of the primary generator action for the ML_LWFA
 * simulation.
 *
 * This file implements the `PrimaryGeneratorAction` class, which
 * handles the generation of primary particles for Geant4 events in the ML_LWFA
 * project.
 *
 * Two generation modes are supported:
 *  1. **ONNX model inference**: Beam parameters (energy, charge, emittance,
 * transverse positions, and momenta) are predicted by a neural network model
 * and used to configure the particle gun.
 *  2. **Geant4 GeneralParticleSource (GPS)**: Standard Geant4 particle
 * generation.
 *
 * Features:
 *  - Energy smearing with Gaussian fluctuations.
 *
 * Usage:
 *  - Instantiate the class and assign it to the Geant4 run manager via
 * `SetUserAction`.
 *  - Configure the ONNX model or GPS via the associated messenger.
 *
 * @note Multithreading is supported;.
 *
 * @authors Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @authors Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "PrimaryGeneratorAction.hh"

/**
 * @brief Constructor for the primary generator action.
 *
 * Initializes the particle gun, particle source, ONNX inference engine, and
 * the associated UI messenger.
 *
 */
PrimaryGeneratorAction::PrimaryGeneratorAction() : G4VUserPrimaryGeneratorAction()
{
  fPrimaryGeneratorMessenger = std::make_unique<PrimaryGeneratorMessenger>();
  particleGun = new G4ParticleGun(1);
  particleSource = new G4GeneralParticleSource();

#ifdef ML_LWFA_USE_ONNX
  onnxInference = std::make_unique<OnnxInference>("model2.onnx");
#endif
}

/**
 * @brief Destructor.
 *
 * Cleans up allocated resources such as the particle gun and particle source.
 */
PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
  delete particleGun;
  delete particleSource;
}

void PrimaryGeneratorAction::UpdateParticleDefinition()
{
  particleDefinition =
    G4ParticleTable::GetParticleTable()->FindParticle(OnnxParameters::Instance().GetParticleName());

  if (!particleDefinition)
  {
    G4cerr << "Particle doesn't exist : RUN ABORT" << G4endl;
    G4RunManager::GetRunManager()->AbortRun();
    return;
  }
}

/**
 * @brief Generate primary particles for a simulation event.
 *
 * Depending on the ONNX status, this function either:
 *  - Uses the ONNX model inference to generate beam parameters and configure
 *    the particle gun.
 *  - Uses the Geant4 GeneralParticleSource (GPS) to generate the particle.
 *
 * @param anEvent Pointer to the Geant4 event where primary particles are
 * generated.
 */
void PrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
  // Récupération thread-safe des paramètres définis par le messenger
  const OnnxParameters& global_params = OnnxParameters::Instance();

  UpdateParticleDefinition();

  // Copie des autres paramètres atomiques
  G4int status = global_params.GetStatusONNX();
  // ####################### CASE 1 : GENERATION FROM ONNX MODEL
  // ##########################
  if (status == 1)
  {
#ifdef ML_LWFA_USE_ONNX
    G4double xoff = global_params.GetXoff();
    G4double a0 = global_params.GetA0();
    G4double cn2 = global_params.GetCN2();
    G4double pressure = global_params.GetPressure();
    if (!onnxInference)
    {
      G4cerr << "Error : onnxInference is not initialized !" << G4endl;
      return;
    }

    BeamParameters params = onnxInference->GenerateBeam(xoff, a0, cn2, pressure);

    Ekin = params.Ekin;
    dEkin = params.dEkin;
    Q = params.Q;
    epsb = params.epsb;

    // Add Gaussian fluctuation to kinetic energy
    do
    {
      // Tirage gaussien
      params.Ekin = G4RandGauss::shoot(Ekin, dEkin * Ekin);
    } while (params.Ekin <= 0.0);  // On recommence si Ekin < 0

    // Set particle parameters
    particleGun->SetParticleDefinition(particleDefinition);
    particleGun->SetParticleEnergy(params.Ekin);
    particleGun->SetParticlePosition(G4ThreeVector(params.x, 0, params.z));

    G4double MomentumDirectionY =
      1. / (1. + std::pow(std::tan(params.xp), 2) + std::pow(std::tan(params.zp), 2));
    particleGun->SetParticleMomentumDirection(
      G4ThreeVector(MomentumDirectionY * std::tan(params.xp), MomentumDirectionY,
                    MomentumDirectionY * std::tan(params.zp)));

    particleGun->GeneratePrimaryVertex(anEvent);
#else
    G4Exception("PrimaryGeneratorAction", "PGA0002", FatalException,
                "ONNX status set to 1 but example was built without ONNX "
                "support.\nReconfigure with -D_USE_ONNX=ON.");
#endif
  }

  // ############################ CASE 2 : GENERATION FROM GPS
  // ############################
  else if (status == 0)
  {
    particleSource->GeneratePrimaryVertex(anEvent);
  }

  else
  {
    G4Exception("PrimaryGeneratorAction", "PGA0001", FatalException, "Incorrect ONNX Status.");
  }
}
