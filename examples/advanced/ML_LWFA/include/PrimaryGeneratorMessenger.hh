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

#ifndef PRIMARYGENERATORMESSENGER_HH
#define PRIMARYGENERATORMESSENGER_HH

/**
 * @class PrimaryGeneratorMessenger
 * @brief Provides UI commands to configure the primary generator
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "OnnxParameters.hh"

#include "G4UIcmdWithADouble.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIdirectory.hh"
#include "G4UImessenger.hh"

#include <memory>

class PrimaryGeneratorAction;

class PrimaryGeneratorMessenger : public G4UImessenger
{
  public:
    /**
     * @brief Constructor
     * @param primaryGenerator Pointer to the associated primary generator action
     *
     * Sets up UI commands and directories for controlling the primary generator.
     */
    PrimaryGeneratorMessenger();

    /// Destructor (UI directories and commands are released automatically)
    ~PrimaryGeneratorMessenger() override = default;

    /**
     * @brief Executes a command with a new value
     * @param command Pointer to the issued command
     * @param newValue String representation of the new value
     *
     * Calls the appropriate method in the primary generator based on the command.
     */
    void SetNewValue(G4UIcommand* command, G4String newValue) final;

    /**
     * @brief Retrieves the current value of a command
     * @param command Pointer to the command
     * @return String representing the current value
     */
    G4String GetCurrentValue(G4UIcommand* command) final;

  private:
    // UI directories (declared first, so destroyed after the commands)
    std::unique_ptr<G4UIdirectory> fExampleDir;  ///< Common directory
    std::unique_ptr<G4UIdirectory> fGunDir;  ///< Gun settings /ML_LWFA/gun
    std::unique_ptr<G4UIdirectory> fLaserDir;  ///< Laser settings /ML_LWFA/laser

    // Gun-related commands
    std::unique_ptr<G4UIcmdWithAnInteger> fGunStatusONNXCmd;  ///< ONNX usage status
    std::unique_ptr<G4UIcmdWithAString> fGunParticleNameCmd;  ///< Primary particle name

    // Laser-related commands
    std::unique_ptr<G4UIcmdWithADouble> fLaserOffsetCmd;  ///< Laser focus offset (ML parameter)
    std::unique_ptr<G4UIcmdWithADouble>
      fLaserNormVecPotentialCmd;  ///< Normalized vector potential (ML parameter)
    std::unique_ptr<G4UIcmdWithADouble>
      fLaserFracDopTargetChamberCmd;  ///< Fractional Doppler target chamber (ML parameter)
    std::unique_ptr<G4UIcmdWithADouble> fLaserPressureCmd;  ///< Gas pressure (ML parameter)
};

#endif
