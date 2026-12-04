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
 * @file PrimaryGeneratorMessenger.cc
 * @brief User interface (UI) messenger for the  primary
 * generator.
 *
 * This class provides a set of Geant4 UI commands to control the primary
 * particle generator and machine-learning-based laser parameters in the ML_LWFA
 * simulation.
 *
 * It allows users to:
 *  - Enable or disable ONNX-based particle generation.
 *  - Set the particle type for the simulation.
 *  - Configure laser parameters such as focus offset, normalized vector
 * potential, dopant fraction in the target chamber, and gas pressure.
 *
 * Commands are organized in directories:
 *  - /ML_LWFA/gun/ for particle gun-related commands
 *  - /ML_LWFA/laser/ for laser-related parameters
 *
 * The messenger interacts with the `PrimaryGeneratorAction` and
 * `OnnxParameters` singleton to apply changes in real time.
 *
 * Usage:
 *  - Instantiate the messenger with a pointer to the primary generator action.
 *  - Commands are available in Geant4 UI macros or interactive session.
 *
 * @authors Arnaud HUBER
 * @authors Alexei SYTOV
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "PrimaryGeneratorMessenger.hh"

/**
 * @brief Constructor.
 *
 * Creates UI directories and commands for both the particle gun and the laser
 * parameters.
 */
PrimaryGeneratorMessenger::PrimaryGeneratorMessenger() : G4UImessenger()
{
  // General UI directory
  fExampleDir = std::make_unique<G4UIdirectory>("/ML_LWFA/");
  fExampleDir->SetGuidance("UI commands specific to this example");

  // Particle gun commands directory
  fGunDir = std::make_unique<G4UIdirectory>("/ML_LWFA/gun/");
  fGunDir->SetGuidance("Particle Gun UI commands");

  // Laser commands directory
  fLaserDir = std::make_unique<G4UIdirectory>("/ML_LWFA/laser/");
  fLaserDir->SetGuidance("ML laser parameters UI commands");

  //=====================================
  // Gun Commands
  //=====================================

  /**
   * @brief Command to enable or disable ONNX feature for the gun.
   *
   * Parameter: StatusONNX (0 or 1)
   * - 0: Disable ONNX
   * - 1: Enable ONNX
   */
  fGunStatusONNXCmd = std::make_unique<G4UIcmdWithAnInteger>("/ML_LWFA/gun/setStatusONNX", this);
  fGunStatusONNXCmd->SetGuidance("Enable or disable the feature (0/1)");
  fGunStatusONNXCmd->SetParameterName("StatusONNX", false);
  fGunStatusONNXCmd->SetRange("StatusONNX==0 || StatusONNX==1");
  fGunStatusONNXCmd->AvailableForStates(G4State_PreInit, G4State_Idle, G4State_GeomClosed);
  fGunStatusONNXCmd->SetToBeBroadcasted(true);

  /**
   * @brief Command to set the particle name for the gun.
   *
   * Parameter: ParticleName (string)
   */
  fGunParticleNameCmd = std::make_unique<G4UIcmdWithAString>("/ML_LWFA/gun/setParticleName", this);
  fGunParticleNameCmd->SetGuidance("Set the original particle name");
  fGunParticleNameCmd->SetParameterName("ParticleName", false);
  fGunParticleNameCmd->AvailableForStates(G4State_PreInit, G4State_Idle, G4State_GeomClosed);
  fGunParticleNameCmd->SetToBeBroadcasted(true);

  //=====================================
  // Laser Commands
  //=====================================

  /**
   * @brief Command to set the offset of the laser focus.
   *
   * Parameter: OffsetLaserFocus (double)
   */
  fLaserOffsetCmd =
    std::make_unique<G4UIcmdWithADouble>("/ML_LWFA/laser/setOffsetLaserFocus", this);
  fLaserOffsetCmd->SetGuidance("Set Offset Laser Focus ML ONNX Parameter");
  fLaserOffsetCmd->SetParameterName("OffsetLaserFocus", false);
  fLaserOffsetCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fLaserOffsetCmd->SetToBeBroadcasted(true);

  /**
   * @brief Command to set the normalized vector potential of the laser.
   *
   * Parameter: NormVecPotential (double)
   */
  fLaserNormVecPotentialCmd =
    std::make_unique<G4UIcmdWithADouble>("/ML_LWFA/laser/setNormVecPotential", this);
  fLaserNormVecPotentialCmd->SetGuidance("Set Norm Vec Potential ML ONNX Parameter");
  fLaserNormVecPotentialCmd->SetParameterName("NormVecPotential", false);
  fLaserNormVecPotentialCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fLaserNormVecPotentialCmd->SetToBeBroadcasted(true);

  /**
   * @brief Command to set the fraction of dopant in the target chamber.
   *
   * Parameter: FracDopTargChamber (double)
   */
  fLaserFracDopTargetChamberCmd =
    std::make_unique<G4UIcmdWithADouble>("/ML_LWFA/laser/setFracDopTargetChamber", this);
  fLaserFracDopTargetChamberCmd->SetGuidance("Set Frac Dop Target Chamber ML ONNX Parameter");
  fLaserFracDopTargetChamberCmd->SetParameterName("FracDopTargChamber", false);
  fLaserFracDopTargetChamberCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fLaserFracDopTargetChamberCmd->SetToBeBroadcasted(true);

  /**
   * @brief Command to set the gaz chamber pressure.
   *
   * Parameter: Pressure (double)
   */
  fLaserPressureCmd = std::make_unique<G4UIcmdWithADouble>("/ML_LWFA/laser/setPressure", this);
  fLaserPressureCmd->SetGuidance("Set Pressure ML ONNX Parameter");
  fLaserPressureCmd->SetParameterName("Pressure", false);
  fLaserPressureCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fLaserPressureCmd->SetToBeBroadcasted(true);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @brief Apply a new value from the UI command.
 * @param aCommand Pointer to the UI command used.
 * @param aNewValue New value as string from the UI.
 *
 * Converts the string to the appropriate type and sets it in the
 * primary generator action.
 */

void PrimaryGeneratorMessenger::SetNewValue(G4UIcommand* aCommand, G4String aNewValue)
{
  if (aCommand == fGunStatusONNXCmd.get())
    OnnxParameters::Instance().SetStatusONNX(fGunStatusONNXCmd->GetNewIntValue(aNewValue));
  else if (aCommand == fGunParticleNameCmd.get())
    OnnxParameters::Instance().SetParticleName(aNewValue);
  else if (aCommand == fLaserOffsetCmd.get())
    OnnxParameters::Instance().SetXoff(fLaserOffsetCmd->GetNewDoubleValue(aNewValue));
  else if (aCommand == fLaserNormVecPotentialCmd.get())
    OnnxParameters::Instance().SetA0(fLaserNormVecPotentialCmd->GetNewDoubleValue(aNewValue));
  else if (aCommand == fLaserFracDopTargetChamberCmd.get())
    OnnxParameters::Instance().SetCN2(fLaserFracDopTargetChamberCmd->GetNewDoubleValue(aNewValue));
  else if (aCommand == fLaserPressureCmd.get())
    OnnxParameters::Instance().SetPressure(fLaserPressureCmd->GetNewDoubleValue(aNewValue));
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @brief Get the current value of a UI command.
 * @param aCommand Pointer to the UI command.
 * @return Current value of the command as a string.
 *
 * Retrieves the current value from the primary generator action and
 * converts it to a string for display in the UI.
 */
G4String PrimaryGeneratorMessenger::GetCurrentValue(G4UIcommand* aCommand)
{
  G4String cv;

  if (aCommand == fGunStatusONNXCmd.get())
    cv = fGunStatusONNXCmd->ConvertToString(OnnxParameters::Instance().GetStatusONNX());
  else if (aCommand == fGunParticleNameCmd.get())
    cv = OnnxParameters::Instance().GetParticleName();
  else if (aCommand == fLaserOffsetCmd.get())
    cv = fLaserOffsetCmd->ConvertToString(OnnxParameters::Instance().GetXoff());
  else if (aCommand == fLaserNormVecPotentialCmd.get())
    cv = fLaserNormVecPotentialCmd->ConvertToString(OnnxParameters::Instance().GetA0());
  else if (aCommand == fLaserFracDopTargetChamberCmd.get())
    cv = fLaserFracDopTargetChamberCmd->ConvertToString(OnnxParameters::Instance().GetCN2());
  else if (aCommand == fLaserPressureCmd.get())
    cv = fLaserPressureCmd->ConvertToString(OnnxParameters::Instance().GetPressure());

  return cv;
}
