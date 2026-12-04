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
// G4ImportanceConfigurator
//
// Author: Michael Dressel, CERN
// ----------------------------------------------------------------------

#include "G4ImportanceConfigurator.hh"

#include "G4AutoLock.hh"
#include "G4ImportanceAlgorithm.hh"
#include "G4ImportanceProcess.hh"
#include "G4ProcessManager.hh"
#include "G4ProcessPlacer.hh"
#include "G4ProcessTable.hh"
#include "G4Threading.hh"
#include "G4TransportationManager.hh"

namespace
{
G4Mutex BiasConfigMutex = G4MUTEX_INITIALIZER;
}

G4ImportanceConfigurator::G4ImportanceConfigurator(const G4VPhysicalVolume* worldvolume,
                                                   const G4String& particlename, G4VIStore& istore,
                                                   const G4VImportanceAlgorithm* ialg, G4bool para)
  : fWorld(worldvolume),
    fWorldName(worldvolume->GetName()),
    fPlacer(particlename),
    fIStore(istore),
    fDeleteIalg((!ialg)),
    fIalgorithm(((fDeleteIalg == true) ? new G4ImportanceAlgorithm : ialg)),
    paraflag(para)
{
  ;
}

G4ImportanceConfigurator::G4ImportanceConfigurator(const G4String& worldvolumeName,
                                                   const G4String& particlename, G4VIStore& istore,
                                                   const G4VImportanceAlgorithm* ialg, G4bool para)
  : fWorldName(worldvolumeName),
    fPlacer(particlename),
    fIStore(istore),
    fDeleteIalg((!ialg)),
    fIalgorithm(((fDeleteIalg == true) ? new G4ImportanceAlgorithm : ialg)),
    paraflag(para)
{
  fWorld = G4TransportationManager::GetTransportationManager()
             ->GetNavigatorForTracking()
             ->GetWorldVolume();
  if (paraflag)
    fWorld = G4TransportationManager::GetTransportationManager()->GetParallelWorld(fWorldName);
}

G4ImportanceConfigurator::~G4ImportanceConfigurator()
{
  G4AutoLock l(&BiasConfigMutex);
  for (const auto& item : fImportanceProcesses)
  {
    const auto& entry = item.second;
    entry.manager->RemoveProcess(entry.process);
    // RemoveProcess updates the calling thread's table. Also remove the entry
    // from the table in which a worker registered its process.
    if (entry.table != G4ProcessTable::GetProcessTable())
    {
      entry.table->Remove(entry.process, entry.manager);
    }
    delete entry.process;
  }
  if (fDeleteIalg)
  {
    delete fIalgorithm;
  }
}

void G4ImportanceConfigurator::Configure(G4VSamplerConfigurator* preConf)
{
  G4cout << "G4ImportanceConfigurator:: entering importance configure, paraflag " << paraflag
         << G4endl;
  const G4VTrackTerminator* terminator = 0;
  if (preConf)
  {
    terminator = preConf->GetTrackTerminator();
  }

  G4AutoLock l(&BiasConfigMutex);
  const auto threadId = G4Threading::G4GetThreadId();
  if (fImportanceProcesses.find(threadId) != fImportanceProcesses.end()) return;

  auto importanceProcess =
    new G4ImportanceProcess(*fIalgorithm, fIStore, terminator, "ImportanceProcess", paraflag);

  if (!importanceProcess)
  {
    G4Exception("G4ImportanceConfigurator::Configure()", "FatalError", FatalException,
                "Failed allocation of G4ImportanceProcess !");
  }

  if (paraflag) importanceProcess->SetParallelWorld(fWorld->GetName());
  fPlacer.AddProcessAsSecondDoIt(importanceProcess);
  fImportanceProcesses.emplace(
    threadId, ProcessEntry{importanceProcess,
                           const_cast<G4ProcessManager*>(importanceProcess->GetProcessManager()),
                           G4ProcessTable::GetProcessTable()});
}

const G4VTrackTerminator* G4ImportanceConfigurator::GetTrackTerminator() const
{
  G4AutoLock l(&BiasConfigMutex);
  const auto entry = fImportanceProcesses.find(G4Threading::G4GetThreadId());
  return entry == fImportanceProcesses.end() ? nullptr : entry->second.process;
}

void G4ImportanceConfigurator::SetWorldName(const G4String& name)
{
  G4cout << " G4ImportanceConfigurator:: setting world name: " << name << G4endl;
  fWorldName = name;
}
