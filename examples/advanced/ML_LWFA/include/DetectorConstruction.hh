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

#ifndef DETECTORCONSTRUCTION_HH
#define DETECTORCONSTRUCTION_HH

/**
 * @class DetectorConstruction
 * @brief Defines the detector geometry and magnetic fields for the ML_LWFA
 * simulation.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr> - Alexei SYTOV <sytov@infn.it>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 *
 * This class is responsible for:
 *  - Building the world and detector components.
 *  - Setting visualization attributes.
 *  - Defining quadrupoles, collimators, and experimental sections.
 *  - Handling field configurations (quadrupole gradients, dipole fields).
 *  - Providing user control over geometry display.
 */

#include "Geometry.hh"
#include "GeometryMessenger.hh"
#include "MagneticField.hh"

#include "G4ChordFinder.hh"
#include "G4ClassicalRK4.hh"
#include "G4FieldManager.hh"
#include "G4GeometryManager.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Mag_UsualEqRhs.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4SolidStore.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VisAttributes.hh"

class Geometry;
class G4FieldManager;
class GeometryMessenger;
class MagneticField;

class DetectorConstruction final : public G4VUserDetectorConstruction
{
  public:
    /** @brief Default constructor. */
    DetectorConstruction();

    /** @brief Destructor. */
    ~DetectorConstruction() override;

    /** @name Geometry Construction */
    ///@{
    /** @brief Set color for a given logical volume. */
    void SetLogicalVolumeColor(G4LogicalVolume* logicalVolume, const G4String& color);

    /** @brief Create world and base holder. */
    void CreateWorldAndHolder();

    /** @brief Build quadrupole logical volumes. */
    void ConstructQuadrupolesVolume();

    /** @brief Place quadrupoles into the geometry. */
    void ConstructQuadrupoles();

    /** @brief Construct the "Cellule" part of the setup. */
    void ConstructPALLAS_LineGeometry();

    /** @brief Construct Vertical collimators with slit opening modifiable. */
    void ConstructVerticalCollimator();

    /** @brief Construct Horizontal collimators with slit opening modifiable. */
    void ConstructHorizontalCollimator();

    /** @brief Construct dump section in Section 4. */
    void ConstructSection4DumpPart();

    /** @brief Construct sensitive detectors and magnetic fields. */
    void ConstructSDandField() override;

    /** @brief Construct method required by Geant4 kernel. */
    G4VPhysicalVolume* Construct() override;

    /** @name Display Control */
    ///@{
    void SetStatusDisplayDump(const G4int statusdisplay) { fStatusDisplayDump = statusdisplay; };
    void SetStatusDisplayCollimators(const G4int statusdisplay)
    {
      fStatusDisplayCollimators = statusdisplay;
    };
    void SetStatusDisplayQuadrupoles(const G4int statusdisplay)
    {
      fStatusDisplayQuadrupoles = statusdisplay;
    };

    G4int GetStatusDisplayDump() const { return fStatusDisplayDump; }
    G4int GetStatusDisplayCollimators() const { return fStatusDisplayCollimators; }
    G4int GetStatusDisplayQuadrupoles() const { return fStatusDisplayQuadrupoles; }
    ///@}

    /** @name Geometry Parameters */
    ///@{
    void SetQ1Length(const G4double QLength) { fQ1Length = QLength; };
    void SetQ2Length(const G4double QLength) { fQ2Length = QLength; };
    void SetQ3Length(const G4double QLength) { fQ3Length = QLength; };
    void SetQ4Length(const G4double QLength) { fQ4Length = QLength; };
    void SetSourceQ1Distance(const G4double distance) { fSourceQ1Distance = distance; };
    void SetQ1Q2Distance(const G4double distance) { fQ1Q2Distance = distance; };
    void SetQ2Q3Distance(const G4double distance) { fQ2Q3Distance = distance; };
    void SetQ3Q4Distance(const G4double distance) { fQ3Q4Distance = distance; };
    void SetSourceCollimatorsDistance(const G4double distance)
    {
      fSourceCollimatorsDistance = distance;
    };
    void SetVerticalSlitOpening(const G4double opening) { fVerticalSlitOpening = opening; };
    void SetHorizontalSlitOpening(const G4double opening) { fHorizontalSlitOpening = opening; };

    float GetQ1Length() const { return fQ1Length; }
    float GetQ2Length() const { return fQ2Length; }
    float GetQ3Length() const { return fQ3Length; }
    float GetQ4Length() const { return fQ4Length; }
    float GetSourceQ1Distance() const { return fSourceQ1Distance; }
    float GetQ1Q2Distance() const { return fQ1Q2Distance; }
    float GetQ2Q3Distance() const { return fQ2Q3Distance; }
    float GetQ3Q4Distance() const { return fQ3Q4Distance; }
    float GetSourceCollimatorsDistance() const { return fSourceCollimatorsDistance; }
    float GetVerticalSlitOpening() const { return fVerticalSlitOpening; }
    float GetHorizontalSlitOpening() const { return fHorizontalSlitOpening; }
    ///@}

    /** @name Magnetic Field Parameters */
    ///@{
    void SetQ1Gradient(const G4double QGrad) { fQ1Gradient = QGrad; };
    void SetQ2Gradient(const G4double QGrad) { fQ2Gradient = QGrad; };
    void SetQ3Gradient(const G4double QGrad) { fQ3Gradient = QGrad; };
    void SetQ4Gradient(const G4double QGrad) { fQ4Gradient = QGrad; };
    void SetConstantDipoleBField(const G4double BField) { fConstantDipoleBField = BField; };

    float GetQ1Gradient() const { return fQ1Gradient; }
    float GetQ2Gradient() const { return fQ2Gradient; }
    float GetQ3Gradient() const { return fQ3Gradient; }
    float GetQ4Gradient() const { return fQ4Gradient; }
    float GetConstantDipoleBField() const { return fConstantDipoleBField; }
    ///@}

  private:
    /** @brief Geometry handler. */
    std::unique_ptr<Geometry> Geom;

    /** @brief UI messenger for runtime commands. */
    std::unique_ptr<GeometryMessenger> fGeometryMessenger;

    /** @brief Default materials. */
    G4Material* Vacuum;
    G4Material* Material;

    /** @brief Display and field status flags. */
    G4int fStatusDisplayDump = 0;
    G4int fStatusDisplayCollimators = 0;
    G4int fStatusDisplayQuadrupoles = 0;

    /** @brief Default magnetic and geometry values. */
    G4double fConstantDipoleBField = 0.4 * CLHEP::tesla;
    G4double fQ1Length = 0.1 * CLHEP::m;
    G4double fQ2Length = 0.1 * CLHEP::m;
    G4double fQ3Length = 0.2 * CLHEP::m;
    G4double fQ4Length = 0.1 * CLHEP::m;
    G4double fQ1Gradient = 0.0 * CLHEP::tesla / CLHEP::m;
    G4double fQ2Gradient = 0.0 * CLHEP::tesla / CLHEP::m;
    G4double fQ3Gradient = 0.0 * CLHEP::tesla / CLHEP::m;
    G4double fQ4Gradient = 0.0 * CLHEP::tesla / CLHEP::m;
    G4double fSourceQ1Distance = 0.152 * CLHEP::m;
    G4double fQ1Q2Distance = 0.168 * CLHEP::m;
    G4double fQ2Q3Distance = 0.23 * CLHEP::m;
    G4double fQ3Q4Distance = 0.751 * CLHEP::m;
    G4double fSourceCollimatorsDistance = 3000 * CLHEP::mm;
    G4double fVerticalSlitOpening = 60 * CLHEP::mm;
    G4double fHorizontalSlitOpening = 120 * CLHEP::mm;

    /** @brief Logical volumes (geometry definitions). */
    G4LogicalVolume* LogicalWorld = nullptr;
    G4LogicalVolume* LogicalHolder = nullptr;
    G4LogicalVolume* LogicalFakeDiagsChamber = nullptr;
    G4LogicalVolume* LogicalPALLAS_Cellule_Volume = nullptr;
    G4LogicalVolume* LogicalPALLAS_QuadrupoleQ3 = nullptr;
    G4LogicalVolume* LogicalPALLAS_QuadrupoleQ4 = nullptr;
    G4LogicalVolume* LogicalPALLAS_QuadrupoleQ1 = nullptr;
    G4LogicalVolume* LogicalPALLAS_QuadrupoleQ2 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S2_TubeISO1 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S2_TubeISO2 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S3_Tube_ISO = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4_ChambreDipole = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4_Dipole = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4_BS1YAG = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4_BSPEC1YAG = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4_Tube = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4_Tube1 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_CoeurGraphite_1 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_CoeurGraphite_2 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_EnveloppeCu_1 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_EnveloppeCu_2 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_PE_1 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_PE_2 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_PE_3 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_PE_4 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_Plomb_1 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_Plomb_2 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_Plomb_3 = nullptr;
    G4LogicalVolume* LogicalPALLAS_S4Dump_Plomb_4 = nullptr;
    G4LogicalVolume* LogicalPALLAS_Collimator_H = nullptr;
    G4LogicalVolume* LogicalPALLAS_Collimator_V = nullptr;

    /** @brief Physical volumes (placements in space). */
    G4VPhysicalVolume* PhysicalWorld = nullptr;
    G4VPhysicalVolume* PhysicalHolder = nullptr;
    G4VPhysicalVolume* PhysicalFakeDiagsChamber = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_Cellule_Volume = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S2_TubeISO1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S2_TubeISO2 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S3_Tube_ISO = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4_ChambreDipole = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4_Dipole = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4_BS1YAG = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4_BSPEC1YAG = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4_Tube = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4_Tube1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_CoeurGraphite_1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_CoeurGraphite_2 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_EnveloppeCu_1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_EnveloppeCu_2 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_PE_1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_PE_2 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_PE_3 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_PE_4 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_Plomb_1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_Plomb_2 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_Plomb_3 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_S4Dump_Plomb_4 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_Collimator_H1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_Collimator_H2 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_Collimator_V1 = nullptr;
    G4VPhysicalVolume* PhysicalPALLAS_Collimator_V2 = nullptr;

    /** @brief Rotation matrices for component orientation. */
    G4RotationMatrix DontRotate;
    G4RotationMatrix Flip;

    /** @brief Thread-local magnetic field and field manager. */
    static G4ThreadLocal MagneticField* fMagneticField;
    static G4ThreadLocal G4FieldManager* fFieldMgr;
};
#endif
