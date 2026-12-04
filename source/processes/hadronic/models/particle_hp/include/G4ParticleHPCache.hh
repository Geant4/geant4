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
// Per-thread ParticleHP caches. Shared physics tables outlive worker threads,
// so their worker storage must also be released independently of the tables.

// Author: G.Cosmo (CERN), 13.11.2026
// ----------------------------------------------------------------------------
#ifndef G4PARTICLEHPCACHE_HH
#define G4PARTICLEHPCACHE_HH

#include "G4Cache.hh"

#include <memory>

namespace G4ParticleHPCacheDetails
{
void Register(void (*cleanup)(), G4bool ownsObjects);

// Register each cache type once per worker. Master storage retains the normal
// G4Cache lifetime, including use during static destruction.
//
template<class T, G4bool ownsObjects = false>
void Register()
{
  G4ThreadLocalStatic G4bool registered = false;
  if (!registered && G4Threading::IsWorkerThread())
  {
    Register(&G4CacheReference<T>::ClearThreadCache, ownsObjects);
    registered = true;
  }
}
}  // namespace G4ParticleHPCacheDetails

template<class T>
class G4ParticleHPCache
{
  public:

    G4ParticleHPCache() { G4ParticleHPCacheDetails::Register<T>(); }
    G4ParticleHPCache(const G4ParticleHPCache& rhs) : fCache(rhs.fCache)
    {
      G4ParticleHPCacheDetails::Register<T>();
    }
    G4ParticleHPCache& operator=(const G4ParticleHPCache&) = default;

    T& Get() const
    {
      G4ParticleHPCacheDetails::Register<T>();
      return fCache.Get();
    }
    void Put(const T& value) const { Get() = value; }

  private:

    G4Cache<T> fCache;
};

// Pointer caches in ParticleHP own their results, interpolated angular tables
// and photon multiplicities. Store ownership in the cached value so worker
// cleanup can release the pointees as well as the backing containers.
//
template<class T>
class G4ParticleHPCache<T*>
{
  public:

    G4ParticleHPCache() { G4ParticleHPCacheDetails::Register<std::unique_ptr<T>, true>(); }
    G4ParticleHPCache(const G4ParticleHPCache&) = delete;
    G4ParticleHPCache& operator=(const G4ParticleHPCache&) = delete;

    T* Get() const
    {
      G4ParticleHPCacheDetails::Register<std::unique_ptr<T>, true>();
      return fCache.Get().get();
    }
    void Put(T* value) const
    {
      G4ParticleHPCacheDetails::Register<std::unique_ptr<T>, true>();
      fCache.Get().reset(value);
    }

  private:

    G4Cache<std::unique_ptr<T>> fCache;
};

#endif
