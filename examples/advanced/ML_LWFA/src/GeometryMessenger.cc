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
 * @file GeometryMessenger.cc
 * @brief Implementation of the GeometryMessenger class for the ML_LWFA
 * simulation.
 *
 * This file defines the GeometryMessenger class, which inherits
 * from G4UImessenger. It provides an interface for the Geant4 UI to control
 * geometry and field parameters for the simulation.
 *
 * Responsibilities include:
 *  - Creating UI directories and commands for geometry, display, and magnetic
 * field controls.
 *  - Enabling/disabling visualization of geometry components (full geometry,
 * quadrupoles, collimators).
 *  - Setting geometry parameters such as quadrupole lengths and distances
 * between elements.
 *  - Setting magnetic field gradients and dipole field options.
 *  - Passing user-specified values to the DetectorConstruction
 * class.
 *  - Retrieving current command values for UI display.
 *
 * Each UI command is linked to a setter function in the geometry construction
 * to update the simulation configuration dynamically.
 *
 * The UI directories and commands are owned by the messenger through
 * std::unique_ptr, so they are released automatically when it is destroyed.
 *
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @author Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "GeometryMessenger.hh"

#include "DetectorConstruction.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @brief Constructor
 * @param aDetector Pointer to the  geometry construction class
 *
 * This constructor initializes all UI commands and directories for geometry,
 * display, and field control.
 */
GeometryMessenger::GeometryMessenger(DetectorConstruction* aDetector)
  : G4UImessenger(), fGeometry(aDetector)
{
  // Create a main directory for all UI commands related to ML_LWFA simulation
  fExampleDir = std::make_unique<G4UIdirectory>("/ML_LWFA/");
  fExampleDir->SetGuidance("UI commands specific to this example");

  // Create sub-directory for display-related commands
  fDisplayDir = std::make_unique<G4UIdirectory>("/ML_LWFA/display/");
  fDisplayDir->SetGuidance("Display Geometry construction UI commands");

  // Create sub-directory for geometry-related commands
  fGeometryDir = std::make_unique<G4UIdirectory>("/ML_LWFA/geometry/");
  fGeometryDir->SetGuidance("Geometry construction UI commands");

  // Create sub-directory for magnetic field commands
  fFieldDir = std::make_unique<G4UIdirectory>("/ML_LWFA/field/");
  fFieldDir->SetGuidance("Field UI commands");

  // Command to print current geometry and field settings
  fPrintCmd = std::make_unique<G4UIcmdWithoutParameter>("/ML_LWFA/print", this);
  fPrintCmd->SetGuidance("Print current settings.");

  //=====================================
  // Display Commands
  //=====================================

  /**
   * @brief Command to enable/disable display of Full ML_LWFA geometry
   *
   * Parameter: StatusDisplayDump (0 or 1)
   * - 0: Disable Dump Display
   * - 1: Enable Dump Display
   */
  fGeometryStatusDisplayDumpCmd =
    std::make_unique<G4UIcmdWithAnInteger>("/ML_LWFA/display/setStatusDisplayDump", this);
  fGeometryStatusDisplayDumpCmd->SetGuidance("Enable or disable the feature (0/1)");
  fGeometryStatusDisplayDumpCmd->SetParameterName("StatusDisplayDump", false);
  fGeometryStatusDisplayDumpCmd->SetRange("StatusDisplayDump==0 || StatusDisplayDump==1");
  fGeometryStatusDisplayDumpCmd->AvailableForStates(G4State_PreInit, G4State_Idle,
                                                    G4State_GeomClosed);
  fGeometryStatusDisplayDumpCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to enable/disable display of Quadrupoles geometries
   *
   * Parameter: StatusDisplayQuadrupolesGeometry (0 or 1)
   * - 0: Disable Quadrupoles Display
   * - 1: Enable Quadrupoles Display
   */
  fGeometryStatusDisplayQuadrupolesCmd =
    std::make_unique<G4UIcmdWithAnInteger>("/ML_LWFA/display/setStatusDisplayQuadrupoles", this);
  fGeometryStatusDisplayQuadrupolesCmd->SetGuidance("Enable or disable the feature (0/1)");
  fGeometryStatusDisplayQuadrupolesCmd->SetParameterName("StatusDisplayQuadrupoles", false);
  fGeometryStatusDisplayQuadrupolesCmd->SetRange(
    "StatusDisplayQuadrupoles==0 || StatusDisplayQuadrupoles==1");
  fGeometryStatusDisplayQuadrupolesCmd->AvailableForStates(G4State_PreInit, G4State_Idle,
                                                           G4State_GeomClosed);
  fGeometryStatusDisplayQuadrupolesCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to enable/disable display of Collimators geometries
   *
   * Parameter: StatusDisplayCollimatorsGeometry (0 or 1)
   * - 0: Disable Collimators Display
   * - 1: Enable Collimators Display
   */
  fGeometryStatusDisplayCollimatorsCmd =
    std::make_unique<G4UIcmdWithAnInteger>("/ML_LWFA/display/setStatusDisplayCollimators", this);
  fGeometryStatusDisplayCollimatorsCmd->SetGuidance("Enable or disable the feature (0/1)");
  fGeometryStatusDisplayCollimatorsCmd->SetParameterName("StatusDisplayCollimators", false);
  fGeometryStatusDisplayCollimatorsCmd->SetRange(
    "StatusDisplayCollimators==0 || StatusDisplayCollimators==1");
  fGeometryStatusDisplayCollimatorsCmd->AvailableForStates(G4State_PreInit, G4State_Idle,
                                                           G4State_GeomClosed);
  fGeometryStatusDisplayCollimatorsCmd->SetToBeBroadcasted(false);

  //=====================================
  // Geometry Commands
  //=====================================

  /**
   * @brief Command to set the Q1 Length.
   *
   * Parameter: Q1Length (double) unit
   */
  fGeometryQ1LengthCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setQ1Length", this);
  fGeometryQ1LengthCmd->SetGuidance("Set Q1 Length");
  fGeometryQ1LengthCmd->SetParameterName("Q1Length", false);
  fGeometryQ1LengthCmd->SetRange("Q1Length>0.");
  fGeometryQ1LengthCmd->SetUnitCategory("Length");
  fGeometryQ1LengthCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryQ1LengthCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q2 Length.
   *
   * Parameter: Q2Length (double) unit
   */
  fGeometryQ2LengthCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setQ2Length", this);
  fGeometryQ2LengthCmd->SetGuidance("Set Q2 Length");
  fGeometryQ2LengthCmd->SetParameterName("Q2Length", false);
  fGeometryQ2LengthCmd->SetRange("Q2Length>0.");
  fGeometryQ2LengthCmd->SetUnitCategory("Length");
  fGeometryQ2LengthCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryQ2LengthCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q3 Length.
   *
   * Parameter: Q3Length (double) unit
   */
  fGeometryQ3LengthCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setQ3Length", this);
  fGeometryQ3LengthCmd->SetGuidance("Set Q3 Length");
  fGeometryQ3LengthCmd->SetParameterName("Q3Length", false);
  fGeometryQ3LengthCmd->SetRange("Q3Length>0.");
  fGeometryQ3LengthCmd->SetUnitCategory("Length");
  fGeometryQ3LengthCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryQ3LengthCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q4 Length.
   *
   * Parameter: Q4Length (double) unit
   */
  fGeometryQ4LengthCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setQ4Length", this);
  fGeometryQ4LengthCmd->SetGuidance("Set Q4 Length");
  fGeometryQ4LengthCmd->SetParameterName("Q4Length", false);
  fGeometryQ4LengthCmd->SetRange("Q4Length>0.");
  fGeometryQ4LengthCmd->SetUnitCategory("Length");
  fGeometryQ4LengthCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryQ4LengthCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Source - Q1 Distance.
   *
   * Parameter: SourceQ1Distance (double) unit
   */
  fGeometrySourceQ1DistanceCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setSourceQ1Distance", this);
  fGeometrySourceQ1DistanceCmd->SetGuidance("Set Source -- Q1 Distance");
  fGeometrySourceQ1DistanceCmd->SetParameterName("SourceQ1Distance", false);
  fGeometrySourceQ1DistanceCmd->SetRange("SourceQ1Distance>0.");
  fGeometrySourceQ1DistanceCmd->SetUnitCategory("Length");
  fGeometrySourceQ1DistanceCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometrySourceQ1DistanceCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q1 - Q2 Distance.
   *
   * Parameter: Q1Q2Distance (double) unit
   */
  fGeometryQ1Q2DistanceCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setQ1Q2Distance", this);
  fGeometryQ1Q2DistanceCmd->SetGuidance("Set Q1 -- Q2 Distance");
  fGeometryQ1Q2DistanceCmd->SetParameterName("Q1Q2Distance", false);
  fGeometryQ1Q2DistanceCmd->SetRange("Q1Q2Distance>0.");
  fGeometryQ1Q2DistanceCmd->SetUnitCategory("Length");
  fGeometryQ1Q2DistanceCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryQ1Q2DistanceCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q2 - Q3 Distance.
   *
   * Parameter: Q2Q3Distance (double) unit
   */
  fGeometryQ2Q3DistanceCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setQ2Q3Distance", this);
  fGeometryQ2Q3DistanceCmd->SetGuidance("Set Q2 -- Q3 Distance");
  fGeometryQ2Q3DistanceCmd->SetParameterName("Q2Q3Distance", false);
  fGeometryQ2Q3DistanceCmd->SetRange("Q2Q3Distance>0.");
  fGeometryQ2Q3DistanceCmd->SetUnitCategory("Length");
  fGeometryQ2Q3DistanceCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryQ2Q3DistanceCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q3 - Q4 Distance.
   *
   * Parameter: Q3Q4Distance (double) unit
   */
  fGeometryQ3Q4DistanceCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setQ3Q4Distance", this);
  fGeometryQ3Q4DistanceCmd->SetGuidance("Set Q3 -- Q4 Distance");
  fGeometryQ3Q4DistanceCmd->SetParameterName("Q3Q4Distance", false);
  fGeometryQ3Q4DistanceCmd->SetRange("Q3Q4Distance>0.");
  fGeometryQ3Q4DistanceCmd->SetUnitCategory("Length");
  fGeometryQ3Q4DistanceCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryQ3Q4DistanceCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Source - Collimators Distance.
   *
   * Parameter: SourceCollimatorsDistance (double) unit
   */
  fGeometrySourceCollimatorsDistanceCmd = std::make_unique<G4UIcmdWithADoubleAndUnit>(
    "/ML_LWFA/geometry/setSourceCollimatorsDistance", this);
  fGeometrySourceCollimatorsDistanceCmd->SetGuidance("Set Source -- Collimators Distance");
  fGeometrySourceCollimatorsDistanceCmd->SetParameterName("SourceCollimatorsDistance", false);
  fGeometrySourceCollimatorsDistanceCmd->SetRange("SourceCollimatorsDistance>0.");
  fGeometrySourceCollimatorsDistanceCmd->SetUnitCategory("Length");
  fGeometrySourceCollimatorsDistanceCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometrySourceCollimatorsDistanceCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the slit opening of Vertical Collimators.
   *
   * Parameter: Vertical Slit opening (double) unit
   */
  fGeometryVerticalSlitOpeningCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setVerticalSlitOpening", this);
  fGeometryVerticalSlitOpeningCmd->SetGuidance("Set Vertical Slit Opening");
  fGeometryVerticalSlitOpeningCmd->SetParameterName("VerticalSlitOpening", false);
  fGeometryVerticalSlitOpeningCmd->SetRange("VerticalSlitOpening>0.");
  fGeometryVerticalSlitOpeningCmd->SetUnitCategory("Length");
  fGeometryVerticalSlitOpeningCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryVerticalSlitOpeningCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the slit opening of Horizontal Collimators.
   *
   * Parameter: Horizontal Slit opening (double) unit
   */
  fGeometryHorizontalSlitOpeningCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/geometry/setHorizontalSlitOpening", this);
  fGeometryHorizontalSlitOpeningCmd->SetGuidance("Set Horizontal Slit Opening");
  fGeometryHorizontalSlitOpeningCmd->SetParameterName("HorizontalSlitOpening", false);
  fGeometryHorizontalSlitOpeningCmd->SetRange("HorizontalSlitOpening>0.");
  fGeometryHorizontalSlitOpeningCmd->SetUnitCategory("Length");
  fGeometryHorizontalSlitOpeningCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fGeometryHorizontalSlitOpeningCmd->SetToBeBroadcasted(false);

  //=====================================
  // Field Commands
  //=====================================

  new G4UnitDefinition("tesla/m", "T/m", "MagneticGradient", tesla / m);

  /**
   * @brief Command to set the Q1Gradient .
   *
   * Parameter: Q1Gradient (double) in tesla/m
   */
  fFieldQ1GradientCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/field/setQ1Gradient", this);
  fFieldQ1GradientCmd->SetGuidance("Set Q1 Gradient");
  fFieldQ1GradientCmd->SetParameterName("Q1Gradient", false);
  // fFieldQ1GradientCmd->SetRange("Q1Gradient>-100 && Q1Gradient < 100");
  fFieldQ1GradientCmd->SetUnitCategory("MagneticGradient");
  fFieldQ1GradientCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fFieldQ1GradientCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q2Gradient .
   *
   * Parameter: Q2Gradient (double) in tesla/m
   */
  fFieldQ2GradientCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/field/setQ2Gradient", this);
  fFieldQ2GradientCmd->SetGuidance("Set Q2 Gradient");
  fFieldQ2GradientCmd->SetParameterName("Q2Gradient", false);
  // fFieldQ2GradientCmd->SetRange("Q2Gradient>-100 && Q2Gradient < 100");
  fFieldQ2GradientCmd->SetUnitCategory("MagneticGradient");
  fFieldQ2GradientCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fFieldQ2GradientCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q3Gradient .
   *
   * Parameter: Q3Gradient (double) in tesla/m
   */
  fFieldQ3GradientCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/field/setQ3Gradient", this);
  fFieldQ3GradientCmd->SetGuidance("Set Q3 Gradient");
  fFieldQ3GradientCmd->SetParameterName("Q3Gradient", false);
  // fFieldQ3GradientCmd->SetRange("Q3Gradient>-100 && Q3Gradient < 100");
  fFieldQ3GradientCmd->SetUnitCategory("MagneticGradient");
  fFieldQ3GradientCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fFieldQ3GradientCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Q4Gradient .
   *
   * Parameter: Q4Gradient (double) in tesla/m
   */
  fFieldQ4GradientCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/field/setQ4Gradient", this);
  fFieldQ4GradientCmd->SetGuidance("Set Q4 Gradient");
  fFieldQ4GradientCmd->SetParameterName("Q4Gradient", false);
  // fFieldQ4GradientCmd->SetRange("Q4Gradient>-100 && Q4Gradient < 100");
  fFieldQ4GradientCmd->SetUnitCategory("MagneticGradient");
  fFieldQ4GradientCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fFieldQ4GradientCmd->SetToBeBroadcasted(false);

  /**
   * @brief Command to set the Constant Dipole spectrometer B Field Value if
   * Status Map B Field is disabled.
   *
   * Parameter: ConstantDipoleBField (double) in tesla
   */
  fFieldConstantDipoleBFieldCmd =
    std::make_unique<G4UIcmdWithADoubleAndUnit>("/ML_LWFA/field/setConstantDipoleBField", this);
  fFieldConstantDipoleBFieldCmd->SetGuidance("Set Constant Dipole B Field value");
  fFieldConstantDipoleBFieldCmd->SetParameterName("ConstantDipoleBField", false);
  // fFieldConstantDipoleBFieldCmd->SetRange("abs(ConstantDipoleBField) > 0");
  fFieldConstantDipoleBFieldCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fFieldConstantDipoleBFieldCmd->SetToBeBroadcasted(false);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @brief Apply a new value from the UI command.
 * @param aCommand Pointer to the UI command used.
 * @param aNewValue New value as string from the UI.
 *
 * Converts the string to the appropriate type and sets it in the
 * geometry construction.
 */
void GeometryMessenger::SetNewValue(G4UIcommand* aCommand, G4String aNewValue)
{
  if (aCommand == fGeometryStatusDisplayDumpCmd.get())
  {
    fGeometry->SetStatusDisplayDump(fGeometryStatusDisplayDumpCmd->GetNewIntValue(aNewValue));
  }
  else if (aCommand == fGeometryStatusDisplayCollimatorsCmd.get())
  {
    fGeometry->SetStatusDisplayCollimators(
      fGeometryStatusDisplayCollimatorsCmd->GetNewIntValue(aNewValue));
  }
  else if (aCommand == fGeometryStatusDisplayQuadrupolesCmd.get())
  {
    fGeometry->SetStatusDisplayQuadrupoles(
      fGeometryStatusDisplayQuadrupolesCmd->GetNewIntValue(aNewValue));
  }
  else if (aCommand == fGeometryQ1LengthCmd.get())
  {
    fGeometry->SetQ1Length(fGeometryQ1LengthCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryQ2LengthCmd.get())
  {
    fGeometry->SetQ2Length(fGeometryQ2LengthCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryQ3LengthCmd.get())
  {
    fGeometry->SetQ3Length(fGeometryQ3LengthCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryQ4LengthCmd.get())
  {
    fGeometry->SetQ4Length(fGeometryQ4LengthCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometrySourceQ1DistanceCmd.get())
  {
    fGeometry->SetSourceQ1Distance(fGeometrySourceQ1DistanceCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryQ1Q2DistanceCmd.get())
  {
    fGeometry->SetQ1Q2Distance(fGeometryQ1Q2DistanceCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryQ2Q3DistanceCmd.get())
  {
    fGeometry->SetQ2Q3Distance(fGeometryQ2Q3DistanceCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryQ3Q4DistanceCmd.get())
  {
    fGeometry->SetQ3Q4Distance(fGeometryQ3Q4DistanceCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometrySourceCollimatorsDistanceCmd.get())
  {
    fGeometry->SetSourceCollimatorsDistance(
      fGeometrySourceCollimatorsDistanceCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryVerticalSlitOpeningCmd.get())
  {
    fGeometry->SetVerticalSlitOpening(
      fGeometryVerticalSlitOpeningCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fGeometryHorizontalSlitOpeningCmd.get())
  {
    fGeometry->SetHorizontalSlitOpening(
      fGeometryHorizontalSlitOpeningCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fFieldQ1GradientCmd.get())
  {
    fGeometry->SetQ1Gradient(fFieldQ1GradientCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fFieldQ2GradientCmd.get())
  {
    fGeometry->SetQ2Gradient(fFieldQ2GradientCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fFieldQ3GradientCmd.get())
  {
    fGeometry->SetQ3Gradient(fFieldQ3GradientCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fFieldQ4GradientCmd.get())
  {
    fGeometry->SetQ4Gradient(fFieldQ4GradientCmd->GetNewDoubleValue(aNewValue));
  }
  else if (aCommand == fFieldConstantDipoleBFieldCmd.get())
  {
    fGeometry->SetConstantDipoleBField(fFieldConstantDipoleBFieldCmd->GetNewDoubleValue(aNewValue));
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

/**
 * @brief Get the current value of a UI command.
 * @param aCommand Pointer to the UI command.
 * @return Current value of the command as a string.
 *
 * Retrieves the current value from the geometry construction and
 * converts it to a string for display in the UI.
 */
G4String GeometryMessenger::GetCurrentValue(G4UIcommand* aCommand)
{
  G4String cv;

  if (aCommand == fGeometryStatusDisplayDumpCmd.get())
  {
    cv = fGeometryStatusDisplayDumpCmd->ConvertToString(fGeometry->GetStatusDisplayDump());
  }
  else if (aCommand == fGeometryStatusDisplayCollimatorsCmd.get())
  {
    cv = fGeometryStatusDisplayCollimatorsCmd->ConvertToString(
      fGeometry->GetStatusDisplayCollimators());
  }
  else if (aCommand == fGeometryStatusDisplayQuadrupolesCmd.get())
  {
    cv = fGeometryStatusDisplayQuadrupolesCmd->ConvertToString(
      fGeometry->GetStatusDisplayQuadrupoles());
  }
  else if (aCommand == fGeometryQ1LengthCmd.get())
  {
    cv = fGeometryQ1LengthCmd->ConvertToString(fGeometry->GetQ1Length(), "m");
  }
  else if (aCommand == fGeometryQ2LengthCmd.get())
  {
    cv = fGeometryQ2LengthCmd->ConvertToString(fGeometry->GetQ2Length(), "m");
  }
  else if (aCommand == fGeometryQ3LengthCmd.get())
  {
    cv = fGeometryQ3LengthCmd->ConvertToString(fGeometry->GetQ3Length(), "m");
  }
  else if (aCommand == fGeometryQ4LengthCmd.get())
  {
    cv = fGeometryQ4LengthCmd->ConvertToString(fGeometry->GetQ4Length(), "m");
  }
  else if (aCommand == fGeometrySourceQ1DistanceCmd.get())
  {
    cv = fGeometrySourceQ1DistanceCmd->ConvertToString(fGeometry->GetSourceQ1Distance(), "m");
  }
  else if (aCommand == fGeometryQ1Q2DistanceCmd.get())
  {
    cv = fGeometryQ1Q2DistanceCmd->ConvertToString(fGeometry->GetQ1Q2Distance(), "m");
  }
  else if (aCommand == fGeometryQ2Q3DistanceCmd.get())
  {
    cv = fGeometryQ2Q3DistanceCmd->ConvertToString(fGeometry->GetQ2Q3Distance(), "m");
  }
  else if (aCommand == fGeometryQ3Q4DistanceCmd.get())
  {
    cv = fGeometryQ3Q4DistanceCmd->ConvertToString(fGeometry->GetQ3Q4Distance(), "m");
  }
  else if (aCommand == fGeometrySourceCollimatorsDistanceCmd.get())
  {
    cv = fGeometrySourceCollimatorsDistanceCmd->ConvertToString(
      fGeometry->GetSourceCollimatorsDistance(), "m");
  }
  else if (aCommand == fGeometryVerticalSlitOpeningCmd.get())
  {
    cv = fGeometryVerticalSlitOpeningCmd->ConvertToString(fGeometry->GetVerticalSlitOpening(), "m");
  }
  else if (aCommand == fGeometryHorizontalSlitOpeningCmd.get())
  {
    cv = fGeometryHorizontalSlitOpeningCmd->ConvertToString(fGeometry->GetHorizontalSlitOpening(),
                                                            "m");
  }
  else if (aCommand == fFieldQ1GradientCmd.get())
  {
    cv = fFieldQ1GradientCmd->ConvertToString(fGeometry->GetQ1Gradient(), "T/m");
  }
  else if (aCommand == fFieldQ2GradientCmd.get())
  {
    cv = fFieldQ2GradientCmd->ConvertToString(fGeometry->GetQ2Gradient(), "T/m");
  }
  else if (aCommand == fFieldQ3GradientCmd.get())
  {
    cv = fFieldQ3GradientCmd->ConvertToString(fGeometry->GetQ3Gradient(), "T/m");
  }
  else if (aCommand == fFieldQ4GradientCmd.get())
  {
    cv = fFieldQ4GradientCmd->ConvertToString(fGeometry->GetQ4Gradient(), "T/m");
  }
  else if (aCommand == fFieldConstantDipoleBFieldCmd.get())
  {
    cv = fFieldConstantDipoleBFieldCmd->ConvertToString(fGeometry->GetConstantDipoleBField(), "T");
  }
  return cv;
}
