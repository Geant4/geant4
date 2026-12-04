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

#ifndef ONNXINFERENCE_HH
#define ONNXINFERENCE_HH

#ifdef ML_LWFA_USE_ONNX

/**
 * @class OnnxInference
 * @brief Interface for ONNX model inference for ML_LWFA plasma simulation beam
 * generation
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright (C) Projet ML_LWFA
 */

#  include "globals.hh"

#  include <onnxruntime_cxx_api.h>

struct BeamParameters
{
    G4double Ekin;
    G4double dEkin;
    G4double Q;
    G4double epsb;
    G4double x;
    G4double xp;
    G4double z;
    G4double zp;
};

class OnnxInference
{
  public:
    OnnxInference(const std::string& modelPath);
    BeamParameters GenerateBeam(G4double fXof, G4double fA0, G4double fCN2, G4double fPressure);

  private:
    Ort::Env env;
    Ort::SessionOptions sessionOptions;
    std::unique_ptr<Ort::Session> session;
    Ort::MemoryInfo memoryInfo;
    std::vector<const char*> inputNodeNames;
    std::vector<const char*> outputNodeNames;
};

#endif  // ML_LWFA_USE_ONNX

#endif  // ONNXINFERENCE_HH
