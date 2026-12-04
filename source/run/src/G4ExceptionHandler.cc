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
// G4ExceptionHandler implementation
//
// Author: M.Asai - August 2002
// --------------------------------------------------------------------

#include "G4ExceptionHandler.hh"

#include "G4EventManager.hh"
#include "G4ExceptionHandlerMessenger.hh"
#include "G4Material.hh"
#include "G4ParticleDefinition.hh"
#include "G4RunManager.hh"
#include "G4RunManagerKernel.hh"
#include "G4StateManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SteppingManager.hh"
#include "G4String.hh"
#include "G4Threading.hh"
#include "G4Track.hh"
#include "G4TrackingManager.hh"
#include "G4UIcommand.hh"
#include "G4UnitsTable.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"
#include "G4ios.hh"

#include <cstdlib>

// --------------------------------------------------------------------
G4ExceptionHandler::G4ExceptionHandler()
{
  messenger = new G4ExceptionHandlerMessenger(this);
}

// --------------------------------------------------------------------
G4ExceptionHandler::~G4ExceptionHandler()
{
  oFileMap.clear();
  if (writingToFile) delete allWarningFile;
  delete messenger;
}

// --------------------------------------------------------------------
G4bool G4ExceptionHandler::operator==(const G4ExceptionHandler& right) const
{
  return (this == &right);
}

// --------------------------------------------------------------------
G4bool G4ExceptionHandler::operator!=(const G4ExceptionHandler& right) const
{
  return (this != &right);
}

// --------------------------------------------------------------------
G4bool G4ExceptionHandler::Notify(const char* originOfException, const char* exceptionCode,
                                  G4ExceptionSeverity severity, const char* description)
{
  static const G4String es_banner =
    "\n-------- EEEE ------- G4Exception-START -------- EEEE -------\n";
  static const G4String ee_banner =
    "\n-------- EEEE -------- G4Exception-END --------- EEEE -------\n";
  static const G4String ws_banner =
    "\n-------- WWWW ------- G4Exception-START -------- WWWW -------\n";
  static const G4String we_banner =
    "\n-------- WWWW -------- G4Exception-END --------- WWWW -------\n";
  std::ostringstream message;
  message << "*** G4Exception : " << exceptionCode << G4endl
          << "      issued by : " << originOfException << G4endl << description << G4endl;
  G4bool abortionForCoreDump = false;
  G4ApplicationState aps = G4StateManager::GetStateManager()->GetCurrentState();
  switch (severity)
  {
    case FatalException:
      G4cerr << es_banner << message.str() << "*** Fatal Exception *** core dump ***" << G4endl;
      DumpTrackInfo();
      G4cerr << ee_banner << G4endl;
      abortionForCoreDump = true;
      break;
    case FatalErrorInArgument:
      G4cerr << es_banner << message.str() << "*** Fatal Error In Argument *** core dump ***"
             << G4endl;
      DumpTrackInfo();
      G4cerr << ee_banner << G4endl;
      abortionForCoreDump = true;
      break;
    case RunMustBeAborted:
      if (aps == G4State_GeomClosed || aps == G4State_EventProc)
      {
        G4cerr << es_banner << message.str() << "*** Run Must Be Aborted ***" << G4endl;
        DumpTrackInfo();
        G4cerr << ee_banner << G4endl;
        G4RunManager::GetRunManager()->AbortRun(false);
      }
      abortionForCoreDump = false;
      break;
    case EventMustBeAborted:
      if (aps == G4State_EventProc)
      {
        G4cerr << es_banner << message.str() << "*** Event Must Be Aborted ***" << G4endl;
        DumpTrackInfo();
        G4cerr << ee_banner << G4endl;
        G4RunManager::GetRunManager()->AbortEvent();
      }
      abortionForCoreDump = false;
      break;
    case JustWarning:
      if (IfPrint(exceptionCode))
      {
        if (allWarningFile == nullptr) allWarningFile = &G4cout;
        std::ostringstream wmessage;
        wmessage << "*** G4Exception : " << exceptionCode << G4endl
                 << "      issued by : " << originOfException << G4endl << description << G4endl;
        if (auto ofl = oFileMap.find(exceptionCode); ofl != oFileMap.end())
        {
          *(ofl->second) << ws_banner << wmessage.str() << "*** This is just a warning message. ***"
                         << we_banner << G4endl;
        }
        else
        {
          *allWarningFile << ws_banner << wmessage.str()
                          << "*** This is just a warning message. ***" << we_banner << G4endl;
        }
      }
      abortionForCoreDump = false;
      break;
    default:
      abortionForCoreDump = false;
      break;
  }
  return abortionForCoreDump;
}

// --------------------------------------------------------------------
void G4ExceptionHandler::DumpTrackInfo()
{
  auto dumpStepPoint = [](const char* label, const G4StepPoint* stepPoint) {
    G4cerr << " " << label << " : ";
    if (stepPoint == nullptr)
    {
      G4cerr << "not available" << G4endl;
      return;
    }

    G4cerr << stepPoint->GetPosition();
    G4cerr << " - Physical volume : ";
    G4VPhysicalVolume* physicalVolume = nullptr;
    if (stepPoint->GetTouchableHandle())
    {
      physicalVolume = stepPoint->GetPhysicalVolume();
    }
    if (physicalVolume != nullptr)
    {
      G4cerr << physicalVolume->GetName();
      if (stepPoint->GetMaterial() != nullptr)
      {
        G4cerr << " (" << stepPoint->GetMaterial()->GetName() << ")";
      }
      else
      {
        G4cerr << " (material not available)";
      }
    }
    else
    {
      G4cerr << "not available";
    }
    G4cerr << G4endl;
    if (stepPoint->GetProcessDefinedStep() != nullptr)
    {
      G4cerr << " - defined by : " << stepPoint->GetProcessDefinedStep()->GetProcessName()
             << " - step status : " << stepPoint->GetStepStatus() << G4endl;
    }
    else
    {
      G4cerr << " - defined by : not available" << G4endl;
    }
  };

  const G4Track* theTrack = nullptr;
  const G4Step* theStep = nullptr;
  if (G4StateManager::GetStateManager()->GetCurrentState() == G4State_EventProc)
  {
    G4SteppingManager* steppingMgr =
      G4RunManagerKernel::GetRunManagerKernel()->GetTrackingManager()->GetSteppingManager();
    theTrack = steppingMgr->GetfTrack();
    theStep = steppingMgr->GetfStep();
  }

  if (theTrack == nullptr)
  {
    G4cerr << " **** Track information is not available at this moment" << G4endl;
  }
  else
  {
    G4cerr << "G4Track (" << theTrack << ") - track ID = " << theTrack->GetTrackID()
           << ", parent ID = " << theTrack->GetParentID() << G4endl;
    G4cerr << " Particle type : " << theTrack->GetParticleDefinition()->GetParticleName();
    if (theTrack->GetCreatorProcess() != nullptr)
    {
      G4cerr << " - creator process : " << theTrack->GetCreatorProcess()->GetProcessName()
             << ", creator model : " << theTrack->GetCreatorModelName() << G4endl;
    }
    else
    {
      G4cerr << " - creator process : not available" << G4endl;
    }
    G4cerr << " Kinetic energy : " << G4BestUnit(theTrack->GetKineticEnergy(), "Energy")
           << " - Momentum direction : " << theTrack->GetMomentumDirection() << G4endl;
  }

  if (theStep == nullptr)
  {
    G4cerr << " **** Step information is not available at this moment" << G4endl;
  }
  else
  {
    G4cerr << " Step length : " << G4BestUnit(theStep->GetStepLength(), "Length")
           << " - total energy deposit : " << G4BestUnit(theStep->GetTotalEnergyDeposit(), "Energy")
           << G4endl;
    dumpStepPoint("Pre-step point", theStep->GetPreStepPoint());
    dumpStepPoint("Post-step point", theStep->GetPostStepPoint());
    G4cerr << " *** Note: Step information might not be properly updated." << G4endl;
  }
}

// --------------------------------------------------------------------
G4bool G4ExceptionHandler::IfPrint(const char* errCode)
{
  static const G4String ws_banner =
    "\n-------- WWWW ------- G4Exception-START -------- WWWW -------\n";
  static const G4String we_banner =
    "\n-------- WWWW -------- G4Exception-END --------- WWWW -------\n";
  auto ec = fWarnCount.find(errCode);
  if (ec != fWarnCount.end())
  {
    if (ec->second > 0)
    {
      ec->second--;
      if (ec->second == 0)
      {
        std::ostringstream wmessage;
        wmessage << "*** G4Exception " << errCode << " has reached the maximum number." << G4endl
                 << "This warning message won't be displayed any longer.";
        G4cout << ws_banner << wmessage.str() << we_banner << G4endl;
      }
    }
    else
    {
      return false;
    }
  }
  if (fTotalWarnCount > 0)
  {
    fTotalWarnCount--;
    if (fTotalWarnCount == 0)
    {
      std::ostringstream wmessage;
      wmessage << "*** G4Exception warning messages reached the maximum number." << G4endl
               << "Warning messages won't be displayed any longer.";
      G4cout << ws_banner << wmessage.str() << we_banner << G4endl;
    }
    return true;
  }
  return false;
}

// --------------------------------------------------------------------
void G4ExceptionHandler::SetAllWarningFile(const G4String& fNam)
{
  if (allWarningFile != nullptr && allWarningFile != &G4cout)
  {
    delete allWarningFile;
  }
  if (fNam == "**Screen**")
  {
    allWarningFile = &G4cout;
    writingToFile = false;
  }
  else
  {
    G4String fileName = ModifyFileName(fNam);
    allWarningFile = new std::ofstream(fileName);
    writingToFile = true;
  }
}

// --------------------------------------------------------------------
void G4ExceptionHandler::SetWarningFile(const char* errCode, const G4String& fNam)
{
  if (fNam == "**Screen**")
  {
    oFileMap.erase(errCode);
  }
  else
  {
    G4String fileName = ModifyFileName(fNam);
    oFileMap[errCode] = std::make_unique<std::ofstream>(fileName);
  }
}

// --------------------------------------------------------------------
G4String G4ExceptionHandler::ModifyFileName(const G4String& fNam)
{
  G4String fileName = fNam;
  if (G4Threading::IsMultithreadedApplication() && G4Threading::IsWorkerThread())
  {
    std::size_t loc = fNam.find(".");
    if (loc != std::string::npos)
    {
      fileName = fNam.substr(0, loc) + "_t";
      fileName += G4UIcommand::ConvertToString(G4Threading::G4GetThreadId());
      fileName += fNam.substr(loc + 1, fNam.length() - loc);
    }
    else
    {
      fileName = fNam + "_t" + G4UIcommand::ConvertToString(G4Threading::G4GetThreadId());
    }
  }
  return fileName;
}
