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
/// \file FlashDetectorConstruction.hh

#ifndef FLASHDETECTORCONSTRUCTION_H
#define FLASHDETECTORCONSTRUCTION_H

#include "tls.hh"

#include "G4Material.hh"
#include "G4ThreeVector.hh"
#include "G4UserLimits.hh"
#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class G4VPhysicalVolume;
class G4LogicalVolume;
class FlashApplicator;
class G4VSensitiveDetector;
class G4NistManager;
class G4Tubs;
class G4Box;
class G4Element;
class G4VisAttributes;
class FlashMinibeamTemplate;

class FlashDetectorMessenger;

class FlashDetectorConstruction : public G4VUserDetectorConstruction
{
  public:
    G4VPhysicalVolume* physicalTreatmentRoom;
    G4LogicalVolume* logicTreatmentRoom;
    G4VPhysicalVolume* ConstructPhantom(G4double CollPos);
    // G4VPhysicalVolume *ConstructDetector();
    void ConstructDetector();

    FlashDetectorConstruction();
    virtual ~FlashDetectorConstruction();

    virtual G4VPhysicalVolume* Construct();
    virtual void ConstructSDandField();

    G4bool SetPhantomMaterial(G4String material);
    G4bool SetDetectorMaterial(G4String material);
    void SetAirGap(G4double position);
    void SetPhantomSize(G4double sizeX, G4double sizeY, G4double sizeZ);

    void SetDetectorThickness(G4double thickness);
    void SetDetector_subThickness(G4double thickness_sub);
    void SetDetectorWidth(G4double width);
    void SetDetectorPosition(G4double position);
    void ActivateDetArray(G4bool);
    void ActivateCalorimeter(G4bool);

    G4bool GetActivateCalorimeter() const;
    G4double GetCoreMass() const;

    G4VisAttributes* skyBlue;
    G4VisAttributes* red;
    G4VisAttributes* blue;
    G4VisAttributes* green;

    G4VisAttributes* black;
    G4VisAttributes* white;
    G4VisAttributes* grey;

  private:
    FlashDetectorMessenger* fDetectorMessenger;

    G4Material* airNist;
    G4Material* fPhantomMaterial;
    FlashApplicator* Collimator;

    G4double fAirGap;
    G4double fPhantomSizeX, fPhantomSizeY, fPhantomSizeZ, fPhantom_coordinateX,
      fPosition_coefficient;
    G4ThreeVector fPhantomPosition;
    G4double fDet_thickness, fDet_width, fDet_sub_thickness, fDetectorPosition;
    G4int nDet;
    G4double fDet_ctc;
    G4Element* Si;
    G4Element* C;
    G4Material* SiC;
    G4Material* fDetectorMaterial;
    G4Material* water;
    G4Element* H;
    G4Element* O;
    G4Element* N;
    G4Element* Cl;
    G4Element* Ca;
    G4Material* PMMA;
    G4Material* fGraphiteMaterial;
    G4double fCoreMass;
    G4Box* fPhantom;

    G4Box* fDet_box;
    G4LogicalVolume* fDetLogicalVolume;
    // G4VPhysicalVolume *fDet_phys;
    std::vector<G4VPhysicalVolume*> fDet_phys;
    std::vector<G4VPhysicalVolume*> fDet_sub_phys;

    G4Box* fDet_sub;
    G4LogicalVolume* fDet_sub_LogicalVolume;
    // G4VPhysicalVolume *fDet_sub_phys;

    void DefineMaterials();

    // Calorimeter

    G4Tubs* fCalorimeterPMMA;
    G4Tubs* fCalorimeterAir;
    G4Tubs* fCalorimeterCore;

    G4LogicalVolume* fPMMALogicalVolume;
    G4LogicalVolume* fAirLogicalVolume;
    G4LogicalVolume* fCoreLogicalVolume;

    G4VPhysicalVolume* fPMMAPhysicalVolume;
    G4VPhysicalVolume* fAirPhysicalVolume;
    G4VPhysicalVolume* fCorePhysicalVolume;

    G4double fPMMADiameter, fAirInnerDiameter, fAirOuterDiameter, fCoreDiameter, fPMMAHeight,
      fAirHeight, fCoreHeight, fAirThickness, fPMMAThickness;

    G4LogicalVolume* fPhantomLogicalVolume;
    G4VPhysicalVolume* fPhant_phys;
    G4VPhysicalVolume* fPhantom_physical;

    G4UserLimits* fStepLimit;
    G4bool fCheckOverlaps, fActivateDet, fActivateCalorimeter;

    G4NistManager* nist;

    // minibeam

    FlashMinibeamTemplate* fTemp_;
};

#endif
