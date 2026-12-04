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
// Class G4ParticleHPCache
//
// Author: G.Cosmo (CERN), 13.11.2026
// ----------------------------------------------------------------------------
#include "G4ParticleHPCache.hh"

#include <vector>

namespace
{
struct Entry
{
    void (*cleanup)();
    G4bool ownsObjects;
};

struct WorkerCaches
{
    std::vector<Entry> entries;

    ~WorkerCaches()
    {
      // Interpolated angular tables themselves contain caches. Destroy these
      // owned objects while their scalar/history cache storage is still alive.
      for (const auto& entry : entries)
      {
        if (entry.ownsObjects) entry.cleanup();
      }
      for (const auto& entry : entries)
      {
        if (!entry.ownsObjects) entry.cleanup();
      }
    }
};
}  // namespace

void G4ParticleHPCacheDetails::Register(void (*cleanup)(), G4bool ownsObjects)
{
  static G4ThreadLocal WorkerCaches caches;
  caches.entries.push_back({cleanup, ownsObjects});
}
