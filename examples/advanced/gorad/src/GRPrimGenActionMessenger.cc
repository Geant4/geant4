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

#include "GRPrimGenActionMessenger.hh"

#include "GRDetectorConstruction.hh"

#include "G4Material.hh"
#include "G4ParticleTable.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4RotationMatrix.hh"
#include "G4Threading.hh"
#include "G4ThreeVector.hh"
#include "G4Tokenizer.hh"
#include "G4TouchableCollector.hh"
#include "G4TouchableWalker.hh"
#include "G4TransportationManager.hh"
#include "G4UIcommand.hh"
#include "G4UIdirectory.hh"
#include "G4UImanager.hh"
#include "G4UIparameter.hh"
#include "G4UnitsTable.hh"

#include <fstream>

GRPrimGenActionMessenger::GRPrimGenActionMessenger(G4int verboseLvl) : verboseLevel(verboseLvl)
{
  G4UIparameter* param = nullptr;

  srcDir = new G4UIdirectory("/gorad/source/");
  srcDir->SetGuidance("Define primary particle spectrum.");

  defCmd = new G4UIcommand("/gorad/source/define", this);
  defCmd->SetGuidance("Define primary particle spectrum.");
  defCmd->SetGuidance("[usage] /gorad/source/define pName fName srcType radius unit (x0 y0 z0)");
  defCmd->SetGuidance("  pName : Particle name.");
  defCmd->SetGuidance(
    "  fName : File name of the spectrum. Directory may be preceded to the file name.");
  defCmd->SetGuidance("  srcType : defines how the primaries are generated.");
  defCmd->SetGuidance("            Arb : Generate primaries along with the defined spectrum.");
  defCmd->SetGuidance(
    "            LW  : Generate primaries in flat ditribution with track weight representing the "
    "spectrum.");
  defCmd->SetGuidance(
    "  radius : Radius of the source sphere. If it is set to -1 (default), radius is set to 98% of "
    "the world volume.");
  defCmd->SetGuidance("  unit : Unit of radius value.");
  defCmd->SetGuidance(
    "  x0,y0,z0 : (Optional) location of the center of the sphere (same unit is applied as "
    "radius).");
  defCmd->SetGuidance(
    "             By default the sphere is located at the center of the world volume.");
  defCmd->SetGuidance(
    "[note] This command is not mandatory but alternatively granular /gps/ commands can be used "
    "for defining primary particles.");
  particlePara = new G4UIparameter("pName", 's', false);
  defCmd->SetParameter(particlePara);
  param = new G4UIparameter("fName", 's', false);
  defCmd->SetParameter(param);
  param = new G4UIparameter("srcType", 's', false);
  param->SetParameterCandidates("Arb LW");
  defCmd->SetParameter(param);
  param = new G4UIparameter("radius", 'd', true);
  param->SetParameterRange("radius == -1. || radius>0.");
  param->SetDefaultValue(-1.);
  defCmd->SetParameter(param);
  param = new G4UIparameter("unit", 's', true);
  param->SetDefaultUnit("m");
  defCmd->SetParameter(param);
  param = new G4UIparameter("x0", 'd', true);
  param->SetDefaultValue(0.);
  defCmd->SetParameter(param);
  param = new G4UIparameter("y0", 'd', true);
  param->SetDefaultValue(0.);
  defCmd->SetParameter(param);
  param = new G4UIparameter("z0", 'd', true);
  param->SetDefaultValue(0.);
  defCmd->SetParameter(param);
  defCmd->AvailableForStates(G4State_Idle);
  defCmd->SetToBeBroadcasted(false);

  beamCmd = new G4UIcommand("/gorad/source/beamLine", this);
  beamCmd->SetGuidance("Define beam line profile");
  beamCmd->SetGuidance("[usage] /gorad/source/beamLine pName eKin eUnit z0 z1 radius lUnit theta");
  beamCmd->SetGuidance("  pName : Particle name");
  beamCmd->SetGuidance("  eKin  : Kinetic energy ");
  beamCmd->SetGuidance("  eUnit : Unit of kinetic energy ");
  beamCmd->SetGuidance("  z0, z1 : Start end end position of the beam");
  beamCmd->SetGuidance("  radius : Radius of the beam");
  beamCmd->SetGuidance("  lUnit : Unit of length");
  beamCmd->SetGuidance("  theta : athimus angle in degree");
  particleParaBeam = new G4UIparameter("pName", 's', false);
  beamCmd->SetParameter(particleParaBeam);
  param = new G4UIparameter("eKin", 'd', false);
  beamCmd->SetParameter(param);
  param = new G4UIparameter("eUnit", 's', false);
  param->SetDefaultUnit("GeV");
  beamCmd->SetParameter(param);
  param = new G4UIparameter("z0", 'd', false);
  beamCmd->SetParameter(param);
  param = new G4UIparameter("z1", 'd', false);
  beamCmd->SetParameter(param);
  param = new G4UIparameter("radius", 'd', false);
  param->SetParameterRange("radius>=0.");
  beamCmd->SetParameter(param);
  param = new G4UIparameter("lUnit", 's', false);
  param->SetDefaultUnit("m");
  beamCmd->SetParameter(param);
  param = new G4UIparameter("theta", 'd', true);
  param->SetParameterRange("theta >=0. && theta <= 180.");
  beamCmd->SetParameter(param);
  beamCmd->AvailableForStates(G4State_Idle);
  beamCmd->SetToBeBroadcasted(false);

  riCmd = new G4UIcommand("/gorad/source/riSource", this);
  riCmd->SetGuidance("Define a radio-isotope source");
  riCmd->SetGuidance("[note] physical volume must be defined in GDML geometry file");
  riCmd->SetGuidance("       this command defines the radiation emitted from the volume");
  riCmd->SetGuidance("       primary vertex point is randomly sampled within the volume");
  riCmd->SetGuidance("[note] there must be only one volume with the specified name");
  riCmd->SetGuidance(
    "       the volume must be a placement volume. Replica, parameterized volume are not "
    "supported");
  riCmd->SetGuidance("[usage] /gorad/source/riSource pvName pName eKin eUnit");
  riCmd->SetGuidance("  pvName : physical volume name");
  riCmd->SetGuidance("  pName  : particle name");
  riCmd->SetGuidance("  eKin   : kinetic energy");
  riCmd->SetGuidance("  eUnit  : unit of kinetic energy (default GeV)");
  param = new G4UIparameter("pvName", 's', false);
  riCmd->SetParameter(param);
  particleRI = new G4UIparameter("pName", 's', false);
  riCmd->SetParameter(particleRI);
  param = new G4UIparameter("eKin", 'd', false);
  riCmd->SetParameter(param);
  param = new G4UIparameter("eUnit", 's', true);
  param->SetDefaultUnit("GeV");
  riCmd->SetParameter(param);
  riCmd->AvailableForStates(G4State_Idle);
  riCmd->SetToBeBroadcasted(false);
}

GRPrimGenActionMessenger::~GRPrimGenActionMessenger()
{
  delete defCmd;
  delete beamCmd;
  delete riCmd;
  delete srcDir;
}

void GRPrimGenActionMessenger::SetNewValue(G4UIcommand* command, G4String newVal)
{
  auto UI = G4UImanager::GetUIpointer();
  if (verboseLevel > 0) G4cout << newVal << G4endl;

  G4Tokenizer next(newVal);

  if (command == defCmd)
  {
    if (useBeam || useRI)
    {
      G4ExceptionDescription ed;
      if (useBeam) ed << "ERROR : /gorad/source/beamLine command is already used.\n";
      if (useRI) ed << "ERROR : /gorad/source/riSource command is already used.\n";
      ed << "   /gorad/source/define cannot be used.";
      command->CommandFailed(1, ed);
      return;
    }

    G4String pName = next();
    G4String fName = next();
    std::ifstream specFile;
    specFile.open(fName, std::ios::in);
    if (specFile.fail())
    {
      G4ExceptionDescription ed;
      ed << "ERROR : File <" << fName << "> is not found.";
      command->CommandFailed(ed);
      return;
    }

    G4String srcType = next();
    G4String radius = next();
    G4String unit = next();
    G4double r = StoD(radius);
    if (r < 0.)
    {
      r = GRDetectorConstruction::GetWorldSize() * 0.98;
      radius = DtoS(r);
      unit = "mm";
      G4cout << "################ Radius of the GPS sphere is set to " << r << " (mm)" << G4endl;
    }
    G4String pos = next();
    pos += " ";
    pos += next();
    pos += " ";
    pos += next();

    G4String cmd;
    G4int ec = 0;
    ec = std::max(UI->ApplyCommand("/gps/pos/shape Sphere"), ec);
    cmd = "/gps/pos/centre " + pos + " " + unit;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gps/pos/radius " + radius + " " + unit;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/pos/type Surface"), ec);
    ec = std::max(UI->ApplyCommand("/gps/number 1"), ec);
    cmd = "/gps/particle " + pName;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/ang/type cos"), ec);
    ec = std::max(UI->ApplyCommand("/gps/ang/maxtheta 90.0 deg"), ec);
    ec = std::max(UI->ApplyCommand("/gps/ang/mintheta 0.0 deg"), ec);
    cmd = "/gps/ene/type " + srcType;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/hist/type arb"), ec);

    enum
    {
      bufsize = 128
    };
    static char* line = new char[bufsize];
    while (specFile.good())
    {
      specFile.getline(line, bufsize);
      if (line[(size_t)0] == '#') continue;
      G4String valStr = line;
      G4StrUtil::strip(valStr);
      G4StrUtil::rstrip(valStr, 0x0d);
      if (valStr.size() == 0) continue;
      cmd = "/gps/hist/point " + valStr;
      ec = std::max(UI->ApplyCommand(cmd), ec);
      if (specFile.eof()) break;
    }
    ec = std::max(UI->ApplyCommand("/gps/hist/inter Lin"), ec);

    if (ec > 0)
    {
      G4ExceptionDescription ed;
      ed << "ERROR : Internal error while processing /gorad/source/define command.";
      command->CommandFailed(ec, ed);
    }

    useSource = true;
  }

  else if (command == beamCmd)
  {
    if (useSource || useRI)
    {
      G4ExceptionDescription ed;
      if (useSource) ed << "ERROR : /gorad/source/define command is already used.\n";
      if (useRI) ed << "ERROR : /gorad/source/riSource command is already used.\n";
      ed << "   /gorad/source/beamLine cannot be used.";
      command->CommandFailed(1, ed);
      return;
    }

    G4String pName = next();
    G4String eKin = next();
    G4String eUnit = next();
    G4double z0 = StoD(next());
    G4double z1 = StoD(next());
    G4double radius = StoD(next());
    G4String lUnit = next();
    G4double lUnitVal = beamCmd->ValueOf(lUnit);
    G4String theta = next();

    G4bool pencil = true;
    if (radius > 0.) pencil = false;
    G4double zCenter = (z0 + z1) / 2.;

    G4String pos = "0.0 0.0 " + DtoS(zCenter);

    G4String cmd;
    G4int ec = 0;
    ec = std::max(UI->ApplyCommand("/gps/pos/type Beam"), ec);
    ec = std::max(UI->ApplyCommand("/gps/pos/shape Circle"), ec);
    cmd = "/gps/pos/centre " + pos + " " + lUnit;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gorad/source/cad2mcBeamLine/z0 " + DtoS(z0 * lUnitVal);
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gorad/source/cad2mcBeamLine/z1 " + DtoS(z1 * lUnitVal);
    ec = std::max(UI->ApplyCommand(cmd), ec);
    if (!pencil)
    {
      cmd = "/gps/pos/radius " + DtoS(radius) + " " + lUnit;
      ec = std::max(UI->ApplyCommand(cmd), ec);
    }
    cmd = "/gps/pos/halfz " + DtoS(std::abs(z0 - zCenter)) + " " + lUnit;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/number 1"), ec);
    cmd = "/gps/particle " + pName;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/ene/type Mono"), ec);
    cmd = "/gps/ene/mono " + eKin + " " + eUnit;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/ang/type iso"), ec);
    cmd = "/gps/ang/maxtheta " + theta + " deg";
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/ang/mintheta 0. deg"), ec);

    if (ec > 0)
    {
      G4ExceptionDescription ed;
      ed << "ERROR : Internal error while processing /gorad/source/beamLine command.";
      command->CommandFailed(ec, ed);
    }

    useBeam = true;
  }

  else if (command == riCmd)
  {
    if (useSource || useBeam)
    {
      G4ExceptionDescription ed;
      if (useSource) ed << "ERROR : /gorad/source/define command is already used.\n";
      if (useBeam) ed << "ERROR : /gorad/source/beamLine command is already used.\n";
      ed << "   /gorad/source/riSourcecannot be used.";
      command->CommandFailed(1, ed);
      return;
    }

    G4String pvName = next();
    G4String pName = next();
    G4String eKin = next();
    G4String eUnit = next();

    G4int ec = 0;
    auto* physVol = G4PhysicalVolumeStore::GetInstance()->GetVolume(pvName);
    if (physVol == nullptr)
    {
      G4ExceptionDescription ed;
      ed << "ERROR : volume <" << pvName << "> does not exist.";
      command->CommandFailed(1, ed);
      return;
    }

    G4TouchableCollector listBuilder(physVol);
    G4TouchableWalker lbWalker(listBuilder);
    auto* worldPV = G4TransportationManager::GetTransportationManager()
                      ->GetNavigatorForTracking()
                      ->GetWorldVolume();
    lbWalker.Walk(worldPV);
    auto listOfTouchables = listBuilder.GetListOfMatchingTouchables();

    G4ThreeVector pPos(0., 0., 0.), pMin(0., 0., 0.), pMax(0., 0., 0.);
    G4RotationMatrix pRot;
    G4ThreeVector pRot1(0., 0., 0.), pRot2(0., 0., 0.);
    if (listOfTouchables.size() > 1)
    {
      G4ExceptionDescription ed;
      ed << "Warning : more than one volumes <" << pvName << "> found.\n"
         << "The first volume is used.";
      G4Exception("GRPrimGenActionMessenger::SetNewValue", "GoradEvGen001", JustWarning, ed);
    }
    const char* VolumeTypeNames[4] = {"kNormal", "kReplica", "kParameterised", "kExternal"};
    G4VPhysicalVolume* pv = nullptr;
    for (auto item : listOfTouchables)
    {
      G4int depth = item->GetHistoryDepth();
      pv = item->GetVolume();
      if (pv == nullptr) continue;

      G4bool ifNormal = true;
      G4VSolid* solid = item->GetSolid();
      G4int replicaNo = item->GetReplicaNumber();
      G4LogicalVolume* lv = pv->GetLogicalVolume();
      G4Material* material = (lv != nullptr ? lv->GetMaterial() : nullptr);
      EVolume volumeType = pv->VolumeType();
      G4String volTypeName = G4String(VolumeTypeNames[volumeType]);
      if (volumeType != 0)
      {
        ifNormal = false;
        G4cout << "### The type of physical volume <" << pvName << "> is " << volTypeName
               << ".\n /gorad/source/riSource command does not support this type of volume."
               << G4endl;
      }
      if (solid == nullptr)
      {
        ifNormal = false;
        G4cout << "### The physical volume <" << pvName << "> does not have a valid solid."
               << G4endl;
      }
      if (lv == nullptr)
      {
        ifNormal = false;
        G4cout << "### The physical volume <" << pvName << "> does not have a valid logical volume."
               << G4endl;
      }
      if (material == nullptr)
      {
        ifNormal = false;
        G4cout << "### The physical volume <" << pvName << "> does not have a valid material."
               << G4endl;
      }

      pPos = item->GetTranslation();
      pRot = CLHEP::inverseOf(*(item->GetRotation()));
      pRot1 = pRot.colX();
      pRot2 = pRot.colY();
      if (solid != nullptr) solid->BoundingLimits(pMin, pMax);

      if (!ifNormal)
      {
        G4ExceptionDescription ed;
        G4String logVolName = (lv != nullptr ? lv->GetName() : G4String("-Not-Available-"));
        G4String solidName = (solid != nullptr ? solid->GetName() : G4String("-Not-Available-"));
        G4String materialName =
          (material != nullptr ? lv->GetMaterial()->GetName() : G4String("-Not-Available-"));
        G4String siz = DtoS((pMax.x() - pMin.x()) * 1.001 / 2.) + " "
                       + DtoS((pMax.y() - pMin.y()) * 1.001 / 2.) + " "
                       + DtoS((pMax.z() - pMin.z()) * 1.001 / 2.);
        ed << "Touchable top-volume: "  // << Indent(depth)
           << "[PV] " << pv->GetName() << "  [ type= " << volTypeName << " ] "
           << "  repNum= " << replicaNo << "  pv-copy=" << pv->GetCopyNo()
           << " -- at depth= " << depth << "\n logical volume= '" << logVolName << "' "
           << "\n location = " << pPos << "\n rotation = " << *(item->GetRotation())
           << "\n pMin = " << pMin << "  pMax = " << pMax << "\n solid = '" << solidName << "' "
           << " material = '" << materialName << "' "
           << "\n bounding box siz = " << siz << "\n ERROR : /gorad/source/riSource command failed";
        command->CommandFailed(1, ed);
        return;
      }
      break;
    }

    G4String cmd;
    ec = std::max(UI->ApplyCommand("/gps/pos/type Volume"), ec);
    ec = std::max(UI->ApplyCommand("/gps/pos/shape Para"), ec);
    G4String pos = DtoS(pPos.x()) + " " + DtoS(pPos.y()) + " " + DtoS(pPos.z());
    cmd = "/gps/pos/centre " + pos + " mm";
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gps/pos/rot1 " + DtoS(pRot1.x()) + " " + DtoS(pRot1.y()) + " " + DtoS(pRot1.z());
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gps/pos/rot2 " + DtoS(pRot2.x()) + " " + DtoS(pRot2.y()) + " " + DtoS(pRot2.z());
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gps/pos/halfx " + DtoS((pMax.x() - pMin.x()) * 1.001 / 2.) + " mm";
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gps/pos/halfy " + DtoS((pMax.y() - pMin.y()) * 1.001 / 2.) + " mm";
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gps/pos/halfz " + DtoS((pMax.z() - pMin.z()) * 1.001 / 2.) + " mm";
    ec = std::max(UI->ApplyCommand(cmd), ec);
    cmd = "/gps/pos/confine " + pvName;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/number 1"), ec);
    cmd = "/gps/particle " + pName;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/ene/type Mono"), ec);
    cmd = "/gps/ene/mono " + eKin + " " + eUnit;
    ec = std::max(UI->ApplyCommand(cmd), ec);
    ec = std::max(UI->ApplyCommand("/gps/ang/type iso"), ec);

    if (ec > 0)
    {
      G4ExceptionDescription ed;
      ed << "ERROR : Internal error while processing /gorad/source/riSource command.";
      command->CommandFailed(ec, ed);
    }

    useRI = true;
  }
}

G4String GRPrimGenActionMessenger::GetCurrentValue(G4UIcommand* /*command*/)
{
  G4String val;
  return val;
}

void GRPrimGenActionMessenger::UpdateParticleList()
{
  auto particleTable = G4ParticleTable::GetParticleTable();
  G4String candList;
  for (G4int i = 0; i < particleTable->entries(); i++)
  {
    candList += particleTable->GetParticleName(i) + " ";
  }
  candList += "ion";
  particlePara->SetParameterCandidates(candList);
}
