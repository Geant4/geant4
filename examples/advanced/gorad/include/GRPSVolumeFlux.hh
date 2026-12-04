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
//
// GRPSVolumeFlux
//   Extending G4PSVolumeFlux for recording incoming tracks to a
//   phase-space file
//
// ********************************************************************

#ifndef GRPSVOLUMEFLUX_H
#define GRPSVOLUMEFLUX_H

#include "G4PSDirectionFlag.hh"
#include "G4THitsMap.hh"
#include "G4VPrimitivePlotter.hh"

class GRPSVolumeFlux : public G4VPrimitivePlotter
{
  public:
    GRPSVolumeFlux(const G4String& name, G4int direction = 1, G4int depth = 0);
    ~GRPSVolumeFlux() override = default;

  public:
    void Initialize(G4HCofThisEvent*) override;
    void clear() override;
    void PrintAll() override;

    void SetDivAre(G4bool val) { divare = val; }
    void SetDivCos(G4bool val) { divcos = val; }

    void Record(G4int copyNo, G4int ntID) { ntIDMap[copyNo] = ntID; }

  protected:
    G4bool ProcessHits(G4Step*, G4TouchableHistory*) override;

  private:
    G4int HCID = -1;
    G4int fDirection;
    G4THitsMap<G4double>* EvtMap = nullptr;
    G4bool divare = false;  // divide by the surface area
    G4bool divcos = false;  // divide by cos(theta)
    std::map<G4int, G4int> ntIDMap;  // map of ntuple ID
};

#endif
