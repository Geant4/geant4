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
//  Gorad (Geant4 Open-source Radiation Analysis and Design)
//
//  Author : Makoto Asai
//           SLAC National Accelerator Laboratory and
//           Thomas Jefferson National Accelerator Facility
//
//  Development of Gorad is funded by
//   - NASA Johnson Space Center (JSC) under the contract NNJ15HK11B
//   - DOE SBIR under the contract DE-SC0020720
//
// ********************************************************************
//
// History
//   September 8th, 2020 : first release
//   November 5th, 2026  : second release
//
// ********************************************************************

#include "GRTrackRecorderMessenger.hh"

#include "GRPSVolumeFlux.hh"

#include "G4ScoringManager.hh"
#include "G4Tokenizer.hh"
#include "G4UIcommand.hh"
#include "G4UIparameter.hh"
#include "G4UnitsTable.hh"
#include "G4VPrimitiveScorer.hh"
#include "G4VScoringMesh.hh"

GRTrackRecorderMessenger::GRTrackRecorderMessenger()
{
  fSMan = G4ScoringManager::GetScoringManager();

  recCmd = new G4UIcommand("/score/quantity/recorder", this);
  recCmd->SetGuidance("Volume flux scorer with phase space track recorder.");
  recCmd->SetGuidance(
    "This scorer scores the number of particles getting into the volume "
    "without normalized by the surface area.");
  recCmd->SetGuidance("In addition, this scorer can record tracks getting into the cell.");
  recCmd->SetGuidance("This scorer is an extension of volumeFlux scorer so that");
  recCmd->SetGuidance("it can be used as the replacement of volumeFlux scorer.");
  recCmd->SetGuidance("[Note] This scorer can be set only for probe or real world volume.");
  recCmd->SetGuidance("       For scoring mesh, use volumeFlux scorer.");
  recCmd->SetGuidance("[usage] /score/quantity/recorder qname divcos dflag");
  recCmd->SetGuidance("  qname  :(String) scorer name");
  recCmd->SetGuidance(
    "  divcos :(Bool) divide by cos(theta), where theta is the incident angle (default : false)");
  recCmd->SetGuidance("  dflag  :(Int) direction, 1 : inward (default), 2 : outward");
  G4UIparameter* param = nullptr;
  param = new G4UIparameter("qname", 's', false);
  recCmd->SetParameter(param);
  param = new G4UIparameter("divcos", 'b', true);
  param->SetDefaultValue(0);
  recCmd->SetParameter(param);
  param = new G4UIparameter("dflag", 'i', true);
  param->SetParameterRange("dflag>=1 && dflag<=2");
  param->SetDefaultValue(1);
  recCmd->SetParameter(param);
}

GRTrackRecorderMessenger::~GRTrackRecorderMessenger()
{
  delete recCmd;
}

void GRTrackRecorderMessenger::SetNewValue(G4UIcommand* command, G4String newVal)
{
  using MeshShape = G4VScoringMesh::MeshShape;

  G4VScoringMesh* mesh = fSMan->GetCurrentMesh();
  if (!mesh)
  {
    G4ExceptionDescription ed;
    ed << "ERROR : No mesh is currently open. Open/create a mesh first. Command ignored.";
    command->CommandFailed(ed);
    return;
  }

  G4Tokenizer next(newVal);
  G4String qname = next();
  G4int divcos = StoI(next());
  G4int dflag = StoI(next());
  if (mesh->FindPrimitiveScorer(qname))
  {
    G4ExceptionDescription ed;
    ed << "Primitive scorer <" << qname << "> already defined. Command ignored.";
    command->CommandFailed(ed);
    return;
  }

  auto shape = mesh->GetShape();
  if (shape == MeshShape::realWorldLogVol || shape == MeshShape::probe)
  {
    auto* ir = new GRPSVolumeFlux(qname, dflag, mesh->GetCopyNumberLevel());
    ir->SetDivCos(divcos);
    mesh->SetPrimitiveScorer(ir);
  }
  else
  {
    G4ExceptionDescription ed;
    ed << "Recorder scorer should be used only for probe or real world volume."
       << "\nUse volumeFlux scorer instead. This command is ignored.";
    command->CommandFailed(ed);
  }
}

G4String GRTrackRecorderMessenger::GetCurrentValue(G4UIcommand* /*command*/)
{
  G4String val;
  return val;
}
