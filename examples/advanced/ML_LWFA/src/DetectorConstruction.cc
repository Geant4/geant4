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
 * @file DetectorConstruction.cc
 * @brief Implements the detector geometry and magnetic field setup for the
 * ML_LWFA simulation.
 * @author Arnaud HUBER <huber@lp2ib.in2p3.fr>
 * @date 2025
 * @copyright ML_LWFA Project - GEANT4 Collaboration
 *
 * This file contains the method definitions for the
 * `DetectorConstruction` class declared in
 * `DetectorConstruction.hh`. It manages:
 *  - Construction of the full and simplified detector geometry
 *  - Loading of GDML models for realistic component shapes
 *  - Definition of visualization attributes for logical volumes
 *  - Creation of world and holder volumes
 *  - Construction of quadrupoles, collimators, laser-induced fluorescence (LIF)
 * parts, and other experimental sections
 *  - Assignment of materials to all volumes
 *  - Configuration of the magnetic field and field manager
 *  - Multithread-safe handling of magnetic field instances
 *
 * The geometry construction workflow:
 *  - **Construct()**:
 *      - Cleans any existing geometry to prevent duplication
 *      - Defines rotation matrices for volume placement
 *      - Calls `CreateWorldAndHolder()` to create the world and main holder
 * volume
 *      - Constructs quadrupole containers via `ConstructQuadrupolesVolume()`
 *      - Builds either the full PALLAS geometry
 * (`ConstructFullPALLASGeometry()`) or a simplified version
 * (`ConstructSimplifiedPALLASGeometry()`)
 *      - Optionally adds collimators and realistic quadrupoles if display flags
 * are enabled
 *  - **ConstructFullPALLASGeometry()**:
 *      - Calls construction routines for all experimental sections (Cellule,
 * LIF, Section1-4, Section4Dump)
 *  - **ConstructSimplifiedPALLASGeometry()**:
 *      - Constructs only Section4 to avoid track-stopping issues from CAD-based
 * GDML files
 *  - **ConstructSDandField()**:
 *      - Initializes and configures the magnetic field
 *      - Sets dipole and quadrupole components, lengths, and drift distances
 *      - Creates and attaches a `G4FieldManager` with a Runge–Kutta stepper
 *
 * Thread safety is ensured via:
 *  - `G4ThreadLocal` instances of `MagneticField` and
 * `G4FieldManager`
 *
 * Visualization colors for logical volumes:
 *  - "invis", "black", "white", "gray", "red", "orange", "yellow", "green",
 * "cyan", "blue", "magenta"
 *
 * Notes:
 *  - Full PALLAS geometry is mostly used for visualization purposes.
 *  - Simplified geometry is recommended for production runs to avoid issues
 * with CAD-based GDML files.
 *  - Magnetic field configuration directly impacts particle tracking and beam
 * optics.
 */

#include "DetectorConstruction.hh"

#include <map>

//! Thread-local magnetic field instance
G4ThreadLocal MagneticField* DetectorConstruction::fMagneticField = nullptr;

//! Thread-local field manager instance
G4ThreadLocal G4FieldManager* DetectorConstruction::fFieldMgr = nullptr;

/**
 * @brief Constructor for DetectorConstruction.
 *
 * Initializes the base geometry and attaches the geometry messenger
 * for interactive user control via macro commands.
 */
DetectorConstruction::DetectorConstruction() : G4VUserDetectorConstruction()
{
  Geom = std::make_unique<Geometry>();
  fGeometryMessenger = std::make_unique<GeometryMessenger>(this);
}

/**
 * @brief Destructor for DetectorConstruction.
 */
DetectorConstruction::~DetectorConstruction() = default;

/**
 * @brief Assign a visualization color to a logical volume.
 *
 * Predefined colors can be applied to logical volumes for debugging or
 * visualization.
 *
 * @param logicalVolume Pointer to the logical volume to colorize.
 * @param color Name of the color (e.g. "red", "green", "gray").
 */
void DetectorConstruction::SetLogicalVolumeColor(G4LogicalVolume* logicalVolume,
                                                 const G4String& color)
{
  static const std::map<G4String, G4VisAttributes> palette = [] {
    auto make = [](const G4Colour& c, G4bool solid, G4bool visible = true) {
      G4VisAttributes va(c);
      if (solid) va.SetForceSolid(true);
      va.SetVisibility(visible);
      return va;
    };
    return std::map<G4String, G4VisAttributes>{
      {"invis", make(G4Colour(1.0, 1.0, 1.0), false, false)},
      {"black", make(G4Colour(0, 0, 0, 0.2), true)},
      {"white", make(G4Colour(1, 1, 1, 1.), true)},
      {"gray", make(G4Colour(0.5, 0.5, 0.5, 0.5), false)},
      {"red", make(G4Colour(1, 0, 0, 0.3), true)},
      {"orange", make(G4Colour(1, 0.5, 0, 0.3), true)},
      {"yellow", make(G4Colour(1, 1, 0, 0.5), true)},
      {"green", make(G4Colour(0, 1, 0, 0.3), true)},
      {"cyan", make(G4Colour(0, 1, 1, 0.3), true)},
      {"blue", make(G4Colour(0, 0, 1, 0.5), true)},
      {"magenta", make(G4Colour(1, 0, 1, 0.3), false)}};
  }();

  auto it = palette.find(color);
  if (it != palette.end())
  {
    logicalVolume->SetVisAttributes(&it->second);
  }
  else
  {
    G4ExceptionDescription msg;
    msg << "Unknown visualization color \"" << color << "\" for logical volume \""
        << logicalVolume->GetName() << "\". Available colors:";
    for (const auto& entry : palette)
      msg << " " << entry.first;
    G4Exception("DetectorConstruction::SetLogicalVolumeColor()", "ML_LWFA_Color001", JustWarning,
                msg);
  }
}

/**
 * @brief Create the world and holder volumes.
 *
 * Defines the simulation world as a large vacuum box and
 * places a holder volume inside it for containing components.
 */
void DetectorConstruction::CreateWorldAndHolder()
{
  Vacuum = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");

  G4Box* SolidWorld = new G4Box("SolidWorld", 2.1 * CLHEP::m, 15.1 * CLHEP::m, 2.1 * CLHEP::m);
  LogicalWorld = new G4LogicalVolume(SolidWorld, Vacuum, "LogicalWorld");
  SetLogicalVolumeColor(LogicalWorld, "invis");

  G4Box* SolidHolder = new G4Box("SolidHolder", 2.05 * CLHEP::m, 15.05 * CLHEP::m, 2.05 * CLHEP::m);
  LogicalHolder = new G4LogicalVolume(SolidHolder, Vacuum, "LogicalHolder");
  SetLogicalVolumeColor(LogicalHolder, "invis");

  PhysicalWorld = new G4PVPlacement(G4Transform3D(DontRotate, G4ThreeVector(0, 0, 0)), "World",
                                    LogicalWorld, NULL, false, 0);

  PhysicalHolder = new G4PVPlacement(G4Transform3D(DontRotate, G4ThreeVector(0, 0, 0)),
                                     LogicalHolder, "Holder", LogicalWorld, false, 0);
}

/**
 * @brief Construct quadrupole volumes with simplified shapes.
 *
 * Creates approximate quadrupole representations using parameterized boxes
 * and places them in the beamline.
 */
void DetectorConstruction::ConstructQuadrupolesVolume()
{
  G4RotationMatrix Rotation;
  Rotation.rotateY(45 * CLHEP::deg);

  auto LogicalQ1Volume = Geom->GetQuadrupoleVolume("Q1", 34, fQ1Length, 34);
  auto LogicalQ2Volume = Geom->GetQuadrupoleVolume("Q2", 41, fQ2Length, 41);
  auto LogicalQ3Volume = Geom->GetQuadrupoleVolume("Q3", 49, fQ3Length, 49);
  auto LogicalQ4Volume = Geom->GetQuadrupoleVolume("Q4", 44, fQ4Length, 44);

  // Assign colors
  SetLogicalVolumeColor(LogicalQ1Volume, "gray");
  SetLogicalVolumeColor(LogicalQ2Volume, "gray");
  SetLogicalVolumeColor(LogicalQ3Volume, "gray");
  SetLogicalVolumeColor(LogicalQ4Volume, "gray");

  // Place volumes
  const G4double Position_Q1 = fSourceQ1Distance + fQ1Length / 2;
  const G4double Position_Q2 = Position_Q1 + fQ1Length / 2 + fQ1Q2Distance + fQ2Length / 2;
  const G4double Position_Q3 = Position_Q2 + fQ2Length / 2 + fQ2Q3Distance + fQ3Length / 2;
  const G4double Position_Q4 = Position_Q3 + fQ3Length / 2 + fQ3Q4Distance + fQ4Length / 2;

  new G4PVPlacement(G4Transform3D(Rotation, G4ThreeVector(0, Position_Q1, 0)), LogicalQ1Volume,
                    "Q1Volume", LogicalHolder, false, 0);

  new G4PVPlacement(G4Transform3D(Rotation, G4ThreeVector(0, Position_Q2, 0)), LogicalQ2Volume,
                    "Q2Volume", LogicalHolder, false, 0);

  new G4PVPlacement(G4Transform3D(Rotation, G4ThreeVector(0, Position_Q3, 0)), LogicalQ3Volume,
                    "Q3Volume", LogicalHolder, false, 0);

  new G4PVPlacement(G4Transform3D(Rotation, G4ThreeVector(0, Position_Q4, 0)), LogicalQ4Volume,
                    "Q4Volume", LogicalHolder, false, 0);
}

/**
 * @brief Construct realistic quadrupoles from GDML models.
 *
 * Loads quadrupole geometries from GDML files (CAD models)
 * and places them in the beamline.
 */
void DetectorConstruction::ConstructQuadrupoles()
{
  auto Inox = G4NistManager::Instance()->FindOrBuildMaterial("G4_STAINLESS-STEEL");

  LogicalPALLAS_QuadrupoleQ1 =
    Geom->GetGDMLVolume("gdml_models/Quadrupole_Q1.gdml", "Quadrupole_Q1", Inox);
  LogicalPALLAS_QuadrupoleQ2 =
    Geom->GetGDMLVolume("gdml_models/Quadrupole_Q2.gdml", "Quadrupole_Q2", Inox);
  LogicalPALLAS_QuadrupoleQ3 =
    Geom->GetGDMLVolume("gdml_models/QuadrupoleQ3.gdml", "Quadrupole_Q3", Inox);
  LogicalPALLAS_QuadrupoleQ4 =
    Geom->GetGDMLVolume("gdml_models/QuadrupoleQ4.gdml", "Quadrupole_Q4", Inox);

  // Assign colors
  SetLogicalVolumeColor(LogicalPALLAS_QuadrupoleQ1, "red");
  SetLogicalVolumeColor(LogicalPALLAS_QuadrupoleQ2, "red");
  SetLogicalVolumeColor(LogicalPALLAS_QuadrupoleQ3, "cyan");
  SetLogicalVolumeColor(LogicalPALLAS_QuadrupoleQ4, "cyan");

  // Place volumes
  // Centres of the QxVolume boxes (same formulas as in ConstructQuadrupolesVolume)
  const G4double Centre_Q1 = fSourceQ1Distance + fQ1Length / 2;
  const G4double Centre_Q2 = Centre_Q1 + fQ1Length / 2 + fQ1Q2Distance + fQ2Length / 2;
  const G4double Centre_Q3 = Centre_Q2 + fQ2Length / 2 + fQ2Q3Distance + fQ3Length / 2;
  const G4double Centre_Q4 = Centre_Q3 + fQ3Length / 2 + fQ3Q4Distance + fQ4Length / 2;

  // Place a GDML quadrupole so that the centre of its mesh coincides with the box centre
  auto PlaceQuadrupole = [&](G4LogicalVolume* lv, const G4String& name, G4double boxCentre) {
    G4ThreeVector pMin, pMax;
    lv->GetSolid()->BoundingLimits(pMin, pMax);
    const G4double meshCentreY = 0.5 * (pMin.y() + pMax.y());
    new G4PVPlacement(G4Transform3D(DontRotate, G4ThreeVector(0, boxCentre - meshCentreY, 0)), lv,
                      name, LogicalHolder, false, 0, false);
  };

  PlaceQuadrupole(LogicalPALLAS_QuadrupoleQ1, "QuadrupoleQ1", Centre_Q1);
  PlaceQuadrupole(LogicalPALLAS_QuadrupoleQ2, "QuadrupoleQ2", Centre_Q2);
  PlaceQuadrupole(LogicalPALLAS_QuadrupoleQ3, "QuadrupoleQ3", Centre_Q3);
  PlaceQuadrupole(LogicalPALLAS_QuadrupoleQ4, "QuadrupoleQ4", Centre_Q4);
}

/**
 * @brief Construct the PALLAS line section (without Dump) .
 *
 * Loads GDML models for PALLAS Line Section and places them inside the holder
 * volume.
 */
void DetectorConstruction::ConstructPALLAS_LineGeometry()
{
  Vacuum = G4NistManager::Instance()->FindOrBuildMaterial("G4_Galactic");
  auto Inox = G4NistManager::Instance()->FindOrBuildMaterial("G4_STAINLESS-STEEL");
  auto Al = G4NistManager::Instance()->FindOrBuildMaterial("G4_Al");
  auto Fe = G4NistManager::Instance()->FindOrBuildMaterial("G4_Fe");
  auto elementY = G4NistManager::Instance()->FindOrBuildElement("Y");
  auto elementO = G4NistManager::Instance()->FindOrBuildElement("O");
  auto elementAl = G4NistManager::Instance()->FindOrBuildElement("Al");

  auto YAG = new G4Material("YAG",
                            4.57 * CLHEP::g / CLHEP::cm3,  // 1.053
                            3, kStateSolid, 273.15 * kelvin, 1.0 * atmosphere);

  YAG->AddElement(elementY, 3);
  YAG->AddElement(elementAl, 5);
  YAG->AddElement(elementO, 12);

  LogicalPALLAS_Cellule_Volume =
    Geom->GetGDMLVolume("gdml_models/Volume_cellule.gdml", "Volume_cellule", Vacuum);

  LogicalPALLAS_S2_TubeISO1 =
    Geom->GetGDMLVolume("gdml_models/S2_Tube_ISO_1.gdml", "Tube_ISO_1", Inox);

  LogicalPALLAS_S2_TubeISO2 =
    Geom->GetGDMLVolume("gdml_models/S2_Tube_ISO_2.gdml", "Tube_ISO_2", Inox);

  LogicalPALLAS_S3_Tube_ISO = Geom->GetGDMLVolume("gdml_models/S3_Tube_ISO.gdml", "Tube_ISO", Inox);

  LogicalPALLAS_S4_ChambreDipole =
    Geom->GetGDMLVolume("gdml_models/Chambre_Dipole.gdml", "Chambre_Dipole", Al);
  LogicalPALLAS_S4_Dipole = Geom->GetGDMLVolume("gdml_models/Dipole.gdml", "Dipole", Fe);
  LogicalPALLAS_S4_BS1YAG = Geom->GetGDMLVolume("gdml_models/BS1_YAG.gdml", "BS1_YAG", YAG);
  LogicalPALLAS_S4_BSPEC1YAG =
    Geom->GetGDMLVolume("gdml_models/BSPEC1_YAG.gdml", "BSPEC1_YAG", YAG);

  LogicalPALLAS_S4_Tube = Geom->GetGDMLVolume("gdml_models/S4_Tube.gdml", "Tube", Al);

  LogicalPALLAS_S4_Tube1 = Geom->GetGDMLVolume("gdml_models/S4_Tube1.gdml", "Tube1", Al);

  LogicalFakeDiagsChamber = Geom->GetFakeDiagsChamber();

  // Assign colors
  SetLogicalVolumeColor(LogicalPALLAS_Cellule_Volume, "magenta");
  SetLogicalVolumeColor(LogicalPALLAS_S2_TubeISO1, "cyan");
  SetLogicalVolumeColor(LogicalPALLAS_S2_TubeISO2, "cyan");
  SetLogicalVolumeColor(LogicalPALLAS_S3_Tube_ISO, "orange");
  SetLogicalVolumeColor(LogicalPALLAS_S4_ChambreDipole, "cyan");
  SetLogicalVolumeColor(LogicalPALLAS_S4_Dipole, "red");
  SetLogicalVolumeColor(LogicalPALLAS_S4_BSPEC1YAG, "yellow");
  SetLogicalVolumeColor(LogicalPALLAS_S4_BS1YAG, "yellow");
  SetLogicalVolumeColor(LogicalPALLAS_S4_Tube, "yellow");
  SetLogicalVolumeColor(LogicalPALLAS_S4_Tube1, "yellow");
  SetLogicalVolumeColor(LogicalFakeDiagsChamber, "yellow");

  PhysicalPALLAS_Cellule_Volume =
    new G4PVPlacement(G4Transform3D(DontRotate, G4ThreeVector(0, 0, 0)),
                      LogicalPALLAS_Cellule_Volume, "Cellule_Volume", LogicalHolder, false, 0);

  PhysicalPALLAS_S2_TubeISO1 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S2_TubeISO1, "S2_TubeISO1", LogicalHolder, false, 0);

  PhysicalPALLAS_S2_TubeISO2 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S2_TubeISO2, "S2_TubeISO2", LogicalHolder, false, 0);

  PhysicalPALLAS_S3_Tube_ISO = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S3_Tube_ISO, "S3_Tube_ISO", LogicalHolder, false, 0);

  PhysicalPALLAS_S4_ChambreDipole = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0. * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4_ChambreDipole, "S4_ChambreDipole", LogicalHolder, false, 0);

  PhysicalPALLAS_S4_Dipole = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0. * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4_Dipole, "S4_Dipole", LogicalHolder, false, 0);

  PhysicalPALLAS_S4_BS1YAG = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4_BS1YAG, "S4_BS1_YAG", LogicalHolder, false, 0);

  PhysicalPALLAS_S4_BSPEC1YAG = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4_BSPEC1YAG, "S4_BSPEC1_YAG", LogicalHolder, false, 0);

  PhysicalFakeDiagsChamber = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 3960 * CLHEP::mm, 150 * CLHEP::mm)),
    LogicalFakeDiagsChamber, "S4_FakeDiagsChamber", LogicalHolder, false, 0);

  PhysicalPALLAS_S4_Tube = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4_Tube, "S4_Tube", LogicalHolder, false, 0);

  PhysicalPALLAS_S4_Tube1 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4_Tube1, "S4_Tube1", LogicalHolder, false, 0);
}

void DetectorConstruction::ConstructVerticalCollimator()
{
  LogicalPALLAS_Collimator_V = Geom->GetCollimatorVolume("V");
  Material = G4NistManager::Instance()->FindOrBuildMaterial("G4_STAINLESS-STEEL");
  LogicalPALLAS_Collimator_V->SetMaterial(Material);

  G4GeometryManager::GetInstance()->OpenGeometry();

  auto pipe1 = static_cast<G4Box*>(G4LogicalVolumeStore::GetInstance()->GetVolume("V")->GetSolid());
  pipe1->SetXHalfLength(40 / 2);
  pipe1->SetYHalfLength(120 / 2);
  pipe1->SetZHalfLength(40 / 2);

  SetLogicalVolumeColor(LogicalPALLAS_Collimator_V, "blue");

  G4RotationMatrix* rotationMatrix = new G4RotationMatrix();
  rotationMatrix->rotateX(0.0 * CLHEP::deg);

  G4ThreeVector translation1((-fVerticalSlitOpening / 2 - 40 / 2 * CLHEP::mm),
                             fSourceCollimatorsDistance + 123, 0.0 * CLHEP::mm);

  G4ThreeVector translation2((fVerticalSlitOpening / 2 + 40 / 2 * CLHEP::mm),
                             fSourceCollimatorsDistance + 123, 0.0 * CLHEP::mm);

  PhysicalPALLAS_Collimator_V1 =
    new G4PVPlacement(rotationMatrix, translation1, LogicalPALLAS_Collimator_V,
                      "VerticalCollimator", LogicalHolder, false, 0);
  PhysicalPALLAS_Collimator_V2 =
    new G4PVPlacement(rotationMatrix, translation2, LogicalPALLAS_Collimator_V,
                      "VerticalCollimator", LogicalHolder, false, 0);
}

void DetectorConstruction::ConstructHorizontalCollimator()
{
  LogicalPALLAS_Collimator_H = Geom->GetCollimatorVolume("H");
  Material = G4NistManager::Instance()->FindOrBuildMaterial("G4_STAINLESS-STEEL");
  LogicalPALLAS_Collimator_H->SetMaterial(Material);

  G4GeometryManager::GetInstance()->OpenGeometry();

  auto pipe1 = static_cast<G4Box*>(G4LogicalVolumeStore::GetInstance()->GetVolume("H")->GetSolid());
  pipe1->SetXHalfLength(40 / 2);
  pipe1->SetYHalfLength(60 / 2);
  pipe1->SetZHalfLength(40 / 2);

  SetLogicalVolumeColor(LogicalPALLAS_Collimator_H, "black");

  G4RotationMatrix* rotationMatrix = new G4RotationMatrix();
  rotationMatrix->rotateX(0.0 * CLHEP::deg);

  G4ThreeVector translation1(0.0 * CLHEP::mm, fSourceCollimatorsDistance + 30,
                             (-fHorizontalSlitOpening / 2 - 40 / 2 * CLHEP::mm));

  G4ThreeVector translation2(0.0 * CLHEP::mm, fSourceCollimatorsDistance + 30,
                             (fHorizontalSlitOpening / 2 + 40 / 2 * CLHEP::mm));

  PhysicalPALLAS_Collimator_H1 =
    new G4PVPlacement(rotationMatrix, translation1, LogicalPALLAS_Collimator_H,
                      "HorizontalCollimator", LogicalHolder, false, 0);
  PhysicalPALLAS_Collimator_H2 =
    new G4PVPlacement(rotationMatrix, translation2, LogicalPALLAS_Collimator_H,
                      "HorizontalCollimator", LogicalHolder, false, 0);
}

/**
 * @brief Construct the Section4Dump part (Shieldings, chassis & DiagsChamber).
 *
 * Loads GDML models for section4 dump and places them inside the holder volume.
 */
void DetectorConstruction::ConstructSection4DumpPart()
{
  auto Cu = G4NistManager::Instance()->FindOrBuildMaterial("G4_Cu");
  auto graphite = G4NistManager::Instance()->FindOrBuildMaterial("G4_C");
  auto PE = G4NistManager::Instance()->FindOrBuildMaterial("G4_POLYETHYLENE");

  LogicalPALLAS_S4Dump_CoeurGraphite_1 = Geom->GetGDMLVolume(
    "gdml_models/Beam_Dump_Coeur_Graphite_1.gdml", "Beam_Dump_Coeur_Graphite_1", graphite);

  LogicalPALLAS_S4Dump_CoeurGraphite_2 = Geom->GetGDMLVolume(
    "gdml_models/Beam_Dump_Coeur_Graphite_2.gdml", "Beam_Dump_Coeur_Graphite_2", graphite);

  LogicalPALLAS_S4Dump_EnveloppeCu_1 = Geom->GetGDMLVolume(
    "gdml_models/Beam_Dump_Enveloppe_Cu_1.gdml", "Beam_Dump_Enveloppe_Cu_1", Cu);

  LogicalPALLAS_S4Dump_EnveloppeCu_2 = Geom->GetGDMLVolume(
    "gdml_models/Beam_Dump_Enveloppe_Cu_2.gdml", "Beam_Dump_Enveloppe_Cu_2", Cu);

  LogicalPALLAS_S4Dump_Plomb_1 =
    Geom->GetLeadPlateVolume("LeadPlate_1", 100 * CLHEP::mm, 900 * CLHEP::mm, 1000 * CLHEP::mm);

  LogicalPALLAS_S4Dump_Plomb_2 =
    Geom->GetLeadPlateVolume("LeadPlate_2", 100 * CLHEP::mm, 900 * CLHEP::mm, 1000 * CLHEP::mm);

  LogicalPALLAS_S4Dump_Plomb_3 =
    Geom->GetLeadPlateVolume("LeadPlate_3", 683 * CLHEP::mm, 998 * CLHEP::mm, 160.476 * CLHEP::mm);

  LogicalPALLAS_S4Dump_Plomb_4 =
    Geom->GetLeadPlateVolume("LeadPlate_4", 619.63 * CLHEP::mm, 1000 * CLHEP::mm, 120 * CLHEP::mm);

  LogicalPALLAS_S4Dump_PE_1 =
    Geom->GetGDMLVolume("gdml_models/Beam_Dump_PE_1.gdml", "Beam_Dump_PE_1", PE);

  LogicalPALLAS_S4Dump_PE_2 =
    Geom->GetGDMLVolume("gdml_models/Beam_Dump_PE_2.gdml", "Beam_Dump_PE_2", PE);

  LogicalPALLAS_S4Dump_PE_3 =
    Geom->GetGDMLVolume("gdml_models/Beam_Dump_PE_3.gdml", "Beam_Dump_PE_3", PE);

  LogicalPALLAS_S4Dump_PE_4 =
    Geom->GetGDMLVolume("gdml_models/Beam_Dump_PE_4.gdml", "Beam_Dump_PE_4", PE);

  // Assign colors
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_CoeurGraphite_1, "black");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_CoeurGraphite_2, "black");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_EnveloppeCu_1, "orange");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_EnveloppeCu_2, "orange");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_Plomb_1, "black");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_Plomb_2, "black");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_Plomb_3, "black");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_Plomb_4, "black");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_PE_1, "white");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_PE_2, "white");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_PE_3, "white");
  SetLogicalVolumeColor(LogicalPALLAS_S4Dump_PE_4, "white");

  // Place volumes
  PhysicalPALLAS_S4Dump_CoeurGraphite_1 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_CoeurGraphite_1, "S4Dump_CoeurGraphite_1", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_CoeurGraphite_2 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_CoeurGraphite_2, "S4Dump_CoeurGraphite_2", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_EnveloppeCu_1 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_EnveloppeCu_1, "S4Dump_EnveloppeCu_1", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_EnveloppeCu_2 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_EnveloppeCu_2, "S4Dump_EnveloppeCu_2", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_Plomb_1 = new G4PVPlacement(
    G4Transform3D(DontRotate,
                  G4ThreeVector(-284.993 * CLHEP::mm, 5160.574 * CLHEP::mm, -240 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_Plomb_1, "S4Dump_Plomb_1", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_Plomb_2 = new G4PVPlacement(
    G4Transform3D(DontRotate,
                  G4ThreeVector(285.007 * CLHEP::mm, 5160.574 * CLHEP::mm, -240 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_Plomb_2, "S4Dump_Plomb_2", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_Plomb_3 = new G4PVPlacement(
    G4Transform3D(DontRotate,
                  G4ThreeVector(0.007 * CLHEP::mm, 5160.574 * CLHEP::mm, -820.238 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_Plomb_3, "S4Dump_Plomb_3", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_Plomb_4 = new G4PVPlacement(
    G4Transform3D(DontRotate,
                  G4ThreeVector(0.007 * CLHEP::mm, 5160.574 * CLHEP::mm, 320 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_Plomb_4, "S4Dump_Plomb_4", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_PE_1 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_PE_1, "S4Dump_PE_1", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_PE_2 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_PE_2, "S4Dump_PE_2", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_PE_3 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_PE_3, "S4Dump_PE_3", LogicalHolder, false, 0);

  PhysicalPALLAS_S4Dump_PE_4 = new G4PVPlacement(
    G4Transform3D(DontRotate, G4ThreeVector(0 * CLHEP::mm, 0 * CLHEP::mm, 0 * CLHEP::mm)),
    LogicalPALLAS_S4Dump_PE_4, "S4Dump_PE_4", LogicalHolder, false, 0);
}

/**
 * @brief Construct sensitive detectors and define the magnetic field for the
 * geometry.
 *
 * This method configures the magnetic field used in the simulation.
 * It sets dipole and quadrupole field components, assigns quadrupole lengths
 * and drift distances, and attaches the field manager to the geometry's
 * logical volume hierarchy.
 *
 * Steps performed:
 * - Create and configure a custom magnetic field
 * (`MagneticField`).
 * - Set dipole field.
 * - Define quadrupole gradients, lengths, and drift distances.
 * - Initialize the `G4FieldManager` and attach a chord finder with a
 *   Runge–Kutta 4th order stepper.
 * - Apply the magnetic field manager to all daughter logical volumes.
 *
 * @note The magnetic field configuration directly affects particle
 *       transport and beam optics in the Geant4 simulation.
 */
void DetectorConstruction::ConstructSDandField()
{
  // --- Magnetic field configuration ---------------------------------------
  fMagneticField = new MagneticField();

  /// Set constant dipole magnetic field
  fMagneticField->SetDipoleField(fConstantDipoleBField);

  /// Configure quadrupole gradients (Tesla = 0.001 * MV * ns / mm²)
  fMagneticField->SetGradient(0, fQ1Gradient);
  fMagneticField->SetGradient(1, fQ2Gradient);
  fMagneticField->SetGradient(2, fQ3Gradient);
  fMagneticField->SetGradient(3, fQ4Gradient);

  /// Configure quadrupole lengths
  fMagneticField->SetQLength(0, GetQ1Length());
  fMagneticField->SetQLength(1, GetQ2Length());
  fMagneticField->SetQLength(2, GetQ3Length());
  fMagneticField->SetQLength(3, GetQ4Length());

  /// Configure quadrupole drift distances
  fMagneticField->SetQDrift(0, GetSourceQ1Distance());
  fMagneticField->SetQDrift(1, GetQ1Q2Distance());
  fMagneticField->SetQDrift(2, GetQ2Q3Distance());
  fMagneticField->SetQDrift(3, GetQ3Q4Distance());

  // --- Field manager setup -------------------------------------------------
  fFieldMgr = new G4FieldManager();
  fFieldMgr->SetDetectorField(fMagneticField);
  fFieldMgr->CreateChordFinder(fMagneticField);

  /// Create a chord finder with stepper precision of 1 µm
  G4ChordFinder* chordFinder = new G4ChordFinder(
    fMagneticField, 1e-3 * CLHEP::mm, new G4ClassicalRK4(new G4Mag_UsualEqRhs(fMagneticField)));
  fFieldMgr->SetChordFinder(chordFinder);

  // --- Apply field manager to logical volume hierarchy --------------------
  G4bool forceToAllDaughters = true;
  LogicalHolder->SetFieldManager(fFieldMgr, forceToAllDaughters);
}

/**
 * @brief Construct the full detector geometry for the simulation.
 *
 * This method initializes and builds all the physical volumes required
 * for the simulation. It cleans up any previously defined geometry,
 * applies common rotation matrices, and constructs the detector
 * components according to display flags.
 *
 * Steps performed:
 * - Clean existing geometry and volume stores to avoid duplication.
 * - Define common rotation matrices used for detector components.
 * - Create the world volume and geometry holder.
 * - Construct quadrupoles volume.
 * - Build either the full or simplified ML_LWFA geometry depending
 *   on configuration flags.
 * - Optionally construct collimators and quadrupoles if enabled.
 * - Return the fully initialized world volume.
 *
 * @return Pointer to the top-level physical volume (`PhysicalWorld`)
 *         containing the entire detector setup.
 */
G4VPhysicalVolume* DetectorConstruction::Construct()
{
  // --- Cleanup of previous geometry ----------------------------------------
  G4GeometryManager::GetInstance()->OpenGeometry();
  G4PhysicalVolumeStore::GetInstance()->Clean();
  G4LogicalVolumeStore::GetInstance()->Clean();
  G4SolidStore::GetInstance()->Clean();

  // --- Define common rotation matrices -------------------------------------
  DontRotate.rotateX(0.0 * CLHEP::deg);
  Flip.rotateZ(0 * CLHEP::deg);
  Flip.rotateX(90 * CLHEP::deg);
  Flip.rotateY(0 * CLHEP::deg);

  // #########################################################################
  //  DEFINE GEOMETRY VOLUMES
  // #########################################################################

  /// Create the world and main holder volume
  CreateWorldAndHolder();

  /// Construct quadrupoles container volume
  ConstructQuadrupolesVolume();

  // Construct PALLAS Line Geometry
  ConstructPALLAS_LineGeometry();

  /// Choose if Dump Section is activated or not
  if (fStatusDisplayDump == 1) ConstructSection4DumpPart();

  if (fStatusDisplayCollimators == 1)
  {
    ConstructHorizontalCollimator();
    ConstructVerticalCollimator();
  }

  /// Optionally construct quadrupoles
  if (fStatusDisplayQuadrupoles == 1) ConstructQuadrupoles();

  G4cout << "END OF THE DETECTOR CONSTRUCTION" << G4endl;

  // --- Return the fully constructed world volume ---------------------------
  return PhysicalWorld;
}
