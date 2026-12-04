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

#include "GRPSVolumeFlux.hh"

#include "G4AnalysisManager.hh"
#include "G4GeometryTolerance.hh"
#include "G4StepStatus.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UnitsTable.hh"
#include "G4VPVParameterisation.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VScoreHistFiller.hh"
#include "G4VSolid.hh"

GRPSVolumeFlux::GRPSVolumeFlux(const G4String& name, G4int direction, G4int depth)
  : G4VPrimitivePlotter(name, depth), fDirection(direction)
{}

G4bool GRPSVolumeFlux::ProcessHits(G4Step* aStep, G4TouchableHistory*)
{
  G4StepPoint* preStepPoint = aStep->GetPreStepPoint();
  G4StepPoint* postStepPoint = aStep->GetPostStepPoint();
  G4StepPoint* thisStepPoint = nullptr;
  if (fDirection == 1)  // Score only the inward particle
  {
    if (preStepPoint->GetStepStatus() == fGeomBoundary)
    {
      thisStepPoint = preStepPoint;
    }
    else
    {
      return false;
    }
  }
  else if (fDirection == 2)  // Score only the outward particle
  {
    if (postStepPoint->GetStepStatus() == fGeomBoundary)
    {
      thisStepPoint = postStepPoint;
    }
    else
    {
      return false;
    }
  }

  G4double flux = preStepPoint->GetWeight();

  if (divare || divcos)
  {
    G4VPhysicalVolume* physVol = preStepPoint->GetPhysicalVolume();
    G4VPVParameterisation* physParam = physVol->GetParameterisation();
    G4VSolid* solid = nullptr;
    if (physParam != nullptr)
    {  // for parameterized volume
      auto idx =
        ((G4TouchableHistory*)(preStepPoint->GetTouchable()))->GetReplicaNumber(indexDepth);
      solid = physParam->ComputeSolid(idx, physVol);
      solid->ComputeDimensions(physParam, idx, physVol);
    }
    else
    {  // for ordinary volume
      solid = physVol->GetLogicalVolume()->GetSolid();
    }

    if (divare)
    {
      flux /= solid->GetSurfaceArea();
    }

    if (divcos)
    {
      G4TouchableHandle theTouchable = thisStepPoint->GetTouchableHandle();
      G4ThreeVector pdirection = thisStepPoint->GetMomentumDirection();
      G4ThreeVector localdir =
        theTouchable->GetHistory()->GetTopTransform().TransformAxis(pdirection);
      G4ThreeVector globalPos = thisStepPoint->GetPosition();
      G4ThreeVector localPos =
        theTouchable->GetHistory()->GetTopTransform().TransformPoint(globalPos);
      G4ThreeVector surfNormal = solid->SurfaceNormal(localPos);
      G4double cosT = surfNormal.cosTheta(localdir);
      if (cosT != 0.) flux /= std::abs(cosT);
    }
  }

  G4int index = GetIndex(aStep);
  EvtMap->add(index, flux);

  if (!hitIDMap.empty() && hitIDMap.find(index) != hitIDMap.cend())
  {
    auto filler = G4VScoreHistFiller::Instance();
    if (filler == nullptr)
    {
      G4Exception("GRPSVolumeFlux::ProcessHits", "SCORER0123", JustWarning,
                  "G4TScoreHistFiller is not instantiated!! Histogram is not filled.");
    }
    else
    {
      filler->FillH1(hitIDMap[index], thisStepPoint->GetKineticEnergy(), flux);
    }
  }

  if (!ntIDMap.empty() && ntIDMap.find(index) != ntIDMap.cend())
  {
    auto analysisManager = G4AnalysisManager::Instance();
    auto ntID = ntIDMap[index];
    analysisManager->FillNtupleIColumn(
      ntID, 0, aStep->GetTrack()->GetParticleDefinition()->GetPDGEncoding());
    analysisManager->FillNtupleDColumn(ntID, 1, thisStepPoint->GetPosition().x());
    analysisManager->FillNtupleDColumn(ntID, 2, thisStepPoint->GetPosition().y());
    analysisManager->FillNtupleDColumn(ntID, 3, thisStepPoint->GetPosition().z());
    analysisManager->FillNtupleDColumn(ntID, 4, aStep->GetTrack()->GetMomentum().x());
    analysisManager->FillNtupleDColumn(ntID, 5, aStep->GetTrack()->GetMomentum().y());
    analysisManager->FillNtupleDColumn(ntID, 6, aStep->GetTrack()->GetMomentum().z());
    analysisManager->FillNtupleDColumn(ntID, 7, aStep->GetTrack()->GetTotalEnergy());
    analysisManager->FillNtupleDColumn(ntID, 8, flux);
    analysisManager->AddNtupleRow(ntID);
  }

  return true;
}

void GRPSVolumeFlux::Initialize(G4HCofThisEvent* HCE)
{
  if (HCID < 0) HCID = GetCollectionID(0);
  EvtMap = new G4THitsMap<G4double>(GetMultiFunctionalDetector()->GetName(), GetName());
  HCE->AddHitsCollection(HCID, (G4VHitsCollection*)EvtMap);
}

void GRPSVolumeFlux::clear()
{
  EvtMap->clear();
}

void GRPSVolumeFlux::PrintAll()
{
  G4cout << " MultiFunctionalDet  " << detector->GetName() << G4endl;
  G4cout << " PrimitiveScorer" << GetName() << G4endl;
  G4cout << " Number of entries " << EvtMap->entries() << G4endl;
  for (const auto& [copy, flux] : *(EvtMap->GetMap()))
  {
    G4cout << "  copy no.: " << copy << "  flux  : " << *(flux) << G4endl;
  }
}
