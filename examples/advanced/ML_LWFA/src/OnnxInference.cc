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
 * @file OnnxInference.cc
 * @brief Implementation of ONNX model inference for ML_LWFA plasma beam
 * generation.
 *
 * This file implements the OnnxInference class, which provides
 * a mechanism to generate plasma beam parameters by performing inference
 * on a pre-trained ONNX model. The class handles:
 *  - Initialization of the ONNX runtime environment
 *  - Loading the specified ONNX model file
 *  - Preparing input tensors from physical simulation parameters
 *  - Running inference and converting outputs to physical units
 *  - Sampling transverse beam coordinates (x, z) and momenta (xp, zp)
 *
 * The main purpose is to generate physically realistic beam parameters
 * for use in Geant4 simulations of the ML_LWFA plasma beamline.
 *
 * Input parameters for inference include:
 *  - Laser focal position (fXof)
 *  - Laser normalized amplitude (fA0)
 *  - Plasma density (fCN2)
 *  - Gas pressure (fPressure)
 *
 * Output parameters encapsulated in the BeamParameters structure include:
 *  - Kinetic energy (Ekin) and spread (dEkin)
 *  - Beam charge (Q)
 *  - Normalized emittance (epsb)
 *  - Transverse positions (x, z) and angles (xp, zp)
 *
 * The class uses CLHEP units for all physical quantities.
 *
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @author Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 */

#include "OnnxInference.hh"

#ifdef ML_LWFA_USE_ONNX

#  include "CLHEP/Units/PhysicalConstants.h"
#  include "CLHEP/Units/SystemOfUnits.h"

#  include "Randomize.hh"

#  include <cmath>

/**
 * @brief Constructor
 * @param modelPath Path to the ONNX model file
 *
 * Initializes the ONNX runtime environment, sets session options,
 * and loads the specified ONNX model. Also initializes input and output node
 * names.
 */
OnnxInference::OnnxInference(const std::string& modelPath)
  : env(ORT_LOGGING_LEVEL_WARNING, "plasma"),
    sessionOptions(),
    memoryInfo(Ort::MemoryInfo::CreateCpu(OrtArenaAllocator, OrtMemTypeDefault))
{
  sessionOptions.SetIntraOpNumThreads(1);
  session = std::make_unique<Ort::Session>(env, modelPath.c_str(), sessionOptions);

  // TODO: fill input/output node names according to the ONNX model
  inputNodeNames = {"input"};
  outputNodeNames = {"output"};
}

/**
 * @brief Generates beam parameters using the ONNX model
 * @param fXof Laser focal position
 * @param fA0 Laser normalized amplitude
 * @param fCN2 Plasma density
 * @param fPressure Gas pressure
 * @return BeamParameters structure with the generated beam values
 *
 * This method rescales inputs, runs inference on the ONNX model,
 * converts outputs to physical units, and samples transverse positions/momenta.
 */
BeamParameters OnnxInference::GenerateBeam(G4double fXof, G4double fA0, G4double fCN2,
                                           G4double fPressure)
{
  // Lambda to normalize input values between 0 and 1
  auto rescale = [](G4double val, G4double min, G4double max) {
    return (val - min) / (max - min);
  };

  G4double fXof_rescaled = rescale(fXof, -399.824698, 1798.325132);
  G4double fA0_rescaled = rescale(fA0, 1.100516, 1.849792);
  G4double fCN2_rescaled = rescale(fCN2, 0.002064, 0.119983);
  G4double fPressure_rescaled = rescale(fPressure, 10.094508, 99.957409);

  // Prepare input tensor for ONNX runtime
  std::vector<double> inputValues = {fXof_rescaled, fA0_rescaled, fCN2_rescaled,
                                     fPressure_rescaled};
  std::vector<int64_t> inputDims = {1, (long long)inputValues.size()};
  Ort::Value inputTensor = Ort::Value::CreateTensor<double>(
    memoryInfo, inputValues.data(), inputValues.size(), inputDims.data(), inputDims.size());

  // Run inference
  auto outputTensors = session->Run(Ort::RunOptions{nullptr}, inputNodeNames.data(), &inputTensor,
                                    1, outputNodeNames.data(), outputNodeNames.size());

  float* outVals = outputTensors.front().GetTensorMutableData<float>();

  BeamParameters params;

  // Convert model outputs to physical units
  params.Ekin =
    outVals[0] * (368.2576 * CLHEP::MeV - 43.88486 * CLHEP::MeV) + 43.88486 * CLHEP::MeV;
  params.dEkin = outVals[1] * (5.622887e-1 - 8.269990e-4) + 8.269990e-4;
  params.Q = outVals[2] * (8.376833e-10 - 6.498496e-17) + 6.498496e-17;
  params.epsb = outVals[3] * (7.615750e-5 - 2.504754e-9) + 2.504754e-9;

  G4double eps_z = params.epsb;  // Polarization direction
  G4double eps_x = params.epsb / 2.5;  // Transverse direction

  // Twiss parameters (assume alpha=0, beta=1)
  G4double alphax = 0, betax = 1, alphay = 0, betay = 1;

  // Maximum transverse amplitude: keeps particles inside Q4Volume bore (±22 mm).
  // The Rayleigh factor sqrt(-2*log(U)) is unbounded; tail events would place
  // the primary outside the bore, causing G4Navigator stuck-track warnings.
  const G4double kMaxTransverse = 20.0;

  // Sample X transverse position and momentum (reject if outside bore)
  G4double Ax;
  do
  {
    Ax = std::sqrt(eps_x * betax) * std::sqrt(-2 * std::log(G4UniformRand()));
  } while (Ax > kMaxTransverse);
  G4double psix = CLHEP::twopi * G4UniformRand();
  params.x = Ax * std::cos(psix);
  params.xp = -params.x * alphax / betax - Ax / std::sqrt(betax) * std::sin(psix);

  // Sample Z transverse position and momentum (reject if outside bore)
  G4double Ay;
  do
  {
    Ay = std::sqrt(eps_z * betay) * std::sqrt(-2 * std::log(G4UniformRand()));
  } while (Ay > kMaxTransverse);
  G4double psiy = CLHEP::twopi * G4UniformRand();
  params.z = Ay * std::cos(psiy);
  params.zp = -params.z * alphay / betay - Ay / std::sqrt(betay) * std::sin(psiy);

  return params;
}

#endif  // ML_LWFA_USE_ONNX
