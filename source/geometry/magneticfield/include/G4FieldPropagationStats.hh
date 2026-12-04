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
// G4FieldPropagationStats
//
// Optional per-thread counters for field propagation diagnostics.
// Reset() and GetSnapshot() operate on the calling thread.
//
// Author: Ivana Hrivnacova (IJCLab, Orsay), 2026.
// --------------------------------------------------------------------
#ifndef G4FIELDPROPAGATIONSTATS_HH
#define G4FIELDPROPAGATIONSTATS_HH

#include "globals.hh"

#include <cstdint>

struct G4FieldPropagationStatsData
{
    std::uint64_t fieldEvaluations = 0;
    std::uint64_t rhsEvaluations = 0;
    std::uint64_t integrationTrials = 0;
    std::uint64_t acceptedIntegrationSteps = 0;
    std::uint64_t rejectedIntegrationSteps = 0;
    std::uint64_t quickAdvanceCalls = 0;
    std::uint64_t accurateAdvanceCalls = 0;
    std::uint64_t chordFinderCalls = 0;
    std::uint64_t chordTrials = 0;
    std::uint64_t reintegrations = 0;
    std::uint64_t interpolations = 0;
    std::uint64_t interpolationReuses = 0;
    std::uint64_t fsalDerivativeReuses = 0;
};

class G4FieldPropagationStats
{
  public:

    static constexpr G4bool IsEnabled()
    {
#ifdef G4FIELD_STATISTICS
      return true;
#else
      return false;
#endif
    }

    static void Reset();
    static G4FieldPropagationStatsData GetSnapshot();

    static inline void CountFieldEvaluation();
    static inline void CountRHSEvaluation();
    static inline void CountIntegrationTrial(G4bool accepted);
    static inline void CountQuickAdvance();
    static inline void CountAccurateAdvance();
    static inline void CountChordFinder(G4int trials);
    static inline void CountReintegration();
    static inline void CountInterpolation();
    static inline void CountInterpolationReuse();
    static inline void CountFSALDerivativeReuse();

  private:

    static G4FieldPropagationStatsData& GetMutable();
};

inline void G4FieldPropagationStats::CountFieldEvaluation()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().fieldEvaluations;
#endif
}

inline void G4FieldPropagationStats::CountRHSEvaluation()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().rhsEvaluations;
#endif
}

inline void G4FieldPropagationStats::CountIntegrationTrial(G4bool accepted)
{
#ifdef G4FIELD_STATISTICS
  auto& stats = GetMutable();
  ++stats.integrationTrials;
  if (accepted)
  {
    ++stats.acceptedIntegrationSteps;
  }
  else
  {
    ++stats.rejectedIntegrationSteps;
  }
#else
  (void)accepted;
#endif
}

inline void G4FieldPropagationStats::CountQuickAdvance()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().quickAdvanceCalls;
#endif
}

inline void G4FieldPropagationStats::CountAccurateAdvance()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().accurateAdvanceCalls;
#endif
}

inline void G4FieldPropagationStats::CountChordFinder(G4int trials)
{
#ifdef G4FIELD_STATISTICS
  auto& stats = GetMutable();
  ++stats.chordFinderCalls;
  stats.chordTrials += static_cast<std::uint64_t>(trials);
#else
  (void)trials;
#endif
}

inline void G4FieldPropagationStats::CountReintegration()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().reintegrations;
#endif
}

inline void G4FieldPropagationStats::CountInterpolation()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().interpolations;
#endif
}

inline void G4FieldPropagationStats::CountInterpolationReuse()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().interpolationReuses;
#endif
}

inline void G4FieldPropagationStats::CountFSALDerivativeReuse()
{
#ifdef G4FIELD_STATISTICS
  ++GetMutable().fsalDerivativeReuses;
#endif
}

#endif
