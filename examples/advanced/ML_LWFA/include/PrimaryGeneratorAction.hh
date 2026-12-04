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

#ifndef PRIMARYGENERATORACTION_HH
#define PRIMARYGENERATORACTION_HH

/**
 * @class PrimaryGeneratorAction
 * @brief Defines the primary generator action for the simulation.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "OnnxParameters.hh"
#include "PrimaryGeneratorMessenger.hh"

#include "G4GeneralParticleSource.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4RunManager.hh"
#include "G4UImanager.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"

#ifdef ML_LWFA_USE_ONNX
#  include "OnnxInference.hh"
#endif

class G4ParticleGun;
class G4Event;

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
  public:
#ifdef ML_LWFA_USE_ONNX
    OnnxInference* GetOnnxInference() const { return onnxInference.get(); }
#endif

    PrimaryGeneratorAction();
    ~PrimaryGeneratorAction();
    void GeneratePrimaries(G4Event* anEvent) override;
    void UpdateParticleDefinition();

    double GetML_Xoff() const { return OnnxParameters::Instance().GetXoff(); }
    double GetML_A0() const { return OnnxParameters::Instance().GetA0(); }
    double GetML_CN2() const { return OnnxParameters::Instance().GetCN2(); }
    double GetML_Pressure() const { return OnnxParameters::Instance().GetPressure(); }

    double GetEkin() const { return Ekin; }
    double GetdEkin() const { return dEkin * 100.; }
    double GetQ() const { return Q * 1e12; }
    double GetEPSB() const { return epsb * 1e6; }

  private:
    std::unique_ptr<PrimaryGeneratorMessenger> fPrimaryGeneratorMessenger;

#ifdef ML_LWFA_USE_ONNX
    std::unique_ptr<OnnxInference> onnxInference;
    std::unique_ptr<Ort::Session> fSession;
    const OrtMemoryInfo* fMemory_info = nullptr;
    std::vector<const char*> fInput_node_names = {"input"};
    std::vector<const char*> fOutput_node_names = {"output"};
#endif

    G4ParticleGun* particleGun = nullptr;
    G4GeneralParticleSource* particleSource = nullptr;
    G4ParticleDefinition* particleDefinition = nullptr;

    double Ekin = 1.;
    double dEkin = 1.;
    double Q = 1.;
    double epsb = 1.;
};

#endif
