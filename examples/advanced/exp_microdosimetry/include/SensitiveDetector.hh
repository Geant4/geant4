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
// Authors: Susanna Guatelli, Francesco Romano and Giuliana Milluzzo
// susanna@uow.edu.au, francesco.romano@ct.infn.it, giuliana.milluzzo@ct.infn.it
//
// Code based on basic example B2

#ifndef SENSITIVEDETECTOR_H
#define SENSITIVEDETECTOR_H

#include "AnalysisManager.hh"
#include "SensitiveDetectorHit.hh"

#include "G4VSensitiveDetector.hh"

#include <vector>

class G4Step;
class G4HCofThisEvent;

class SensitiveDetector : public G4VSensitiveDetector
{
  public:
    SensitiveDetector(const G4String& name, const G4String& hitsCollectionName,
                      G4bool isThisAMicrodosimeter, AnalysisManager*,
                      G4bool isSiliconArray = false);

    virtual ~SensitiveDetector();

    // methods from base class
    virtual void Initialize(G4HCofThisEvent* hitCollection);
    virtual G4bool ProcessHits(G4Step* step, G4TouchableHistory* history);
    virtual void EndOfEvent(G4HCofThisEvent* hitCollection);

  private:
    SensitiveDetectorHitsCollection* fHitsCollection;
    AnalysisManager* analysis;
    G4bool isMicrod;
    struct ArrayScore
    {
        G4double edep = 0.;
        G4double path = 0.;
    };
    G4bool isSiliconArray;
    std::map<G4int, ArrayScore> fArrayScores;
};

#endif
