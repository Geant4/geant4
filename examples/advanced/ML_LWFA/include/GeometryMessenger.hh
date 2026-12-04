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

#ifndef GEOMETRYMESSENGER_HH
#define GEOMETRYMESSENGER_HH

/**
 * @class GeometryMessenger
 * @brief UI messenger for the Geometry construction in ML_LWFA simulation
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 *
 * Provides UI commands to setup detector and readout geometry (prior to
 * initialization). Length, distance, gradients and display can be changed.
 */

#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIcmdWithoutParameter.hh"
#include "G4UIdirectory.hh"
#include "G4UImessenger.hh"

#include <memory>

class DetectorConstruction;

class GeometryMessenger : public G4UImessenger
{
  public:
    GeometryMessenger(DetectorConstruction*);
    ~GeometryMessenger() override = default;

    /// Invokes appropriate methods based on the typed command
    void SetNewValue(G4UIcommand*, G4String) final;
    /// Retrieves the current settings
    G4String GetCurrentValue(G4UIcommand*) final;

  private:
    /// Detector construction to setup (not owned)
    DetectorConstruction* fGeometry = nullptr;

    // Directories (declared first, so destroyed after the commands)
    /// Directory common to all commands of this example /ML_LWFA
    std::unique_ptr<G4UIdirectory> fExampleDir;
    /// Directory for display settings /ML_LWFA/display
    std::unique_ptr<G4UIdirectory> fDisplayDir;
    /// Directory for geometry settings /ML_LWFA/geometry
    std::unique_ptr<G4UIdirectory> fGeometryDir;
    /// Directory for field settings /ML_LWFA/field
    std::unique_ptr<G4UIdirectory> fFieldDir;

    /// Command printing current settings
    std::unique_ptr<G4UIcmdWithoutParameter> fPrintCmd;

    /// DISPLAY
    std::unique_ptr<G4UIcmdWithAnInteger> fGeometryStatusDisplayDumpCmd;
    std::unique_ptr<G4UIcmdWithAnInteger> fGeometryStatusDisplayQuadrupolesCmd;
    std::unique_ptr<G4UIcmdWithAnInteger> fGeometryStatusDisplayCollimatorsCmd;

    /// GEOMETRY
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryQ1LengthCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryQ2LengthCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryQ3LengthCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryQ4LengthCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometrySourceQ1DistanceCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryQ1Q2DistanceCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryQ2Q3DistanceCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryQ3Q4DistanceCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometrySourceCollimatorsDistanceCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryVerticalSlitOpeningCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fGeometryHorizontalSlitOpeningCmd;

    /// FIELD
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fFieldQ1GradientCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fFieldQ2GradientCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fFieldQ3GradientCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fFieldQ4GradientCmd;
    std::unique_ptr<G4UIcmdWithADoubleAndUnit> fFieldConstantDipoleBFieldCmd;
};

#endif
