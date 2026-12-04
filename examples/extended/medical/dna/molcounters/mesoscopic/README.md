\page Examplemesoscopic Example mesoscopic

This molecule counter mesoscopic example is provided by the Geant4-DNA collaboration
  (http://geant4-dna.org).

The mesoscopic molecule counter used here (`G4MesoscopicMoleculeCounter`) accumulates
molecule numbers on a spatial mesh (voxel grid).

  Any report or published results obtained using the Geant4-DNA software
  shall cite the following Geant4-DNA collaboration publications:\n
  Med. Phys. 51 (2024) 5873–5889\n
  Med. Phys. 45 (2018) e722-e739\n
  Phys. Med. 31 (2015) 861-874\n
  Med. Phys. 37 (2010) 4692-4708\n
  Int. J. Model. Simul. Sci. Comput. 1 (2010) 157–178\n

## Description


## Geometry

A cubic box of liquid water with a 3.2 µm side length (1.6 µm half-size).
The chemistry bounding box (`ChemistryWorld`) is set to match the detector world volume.

## Particles

Electrons with 100 keV energy, shot from the center of the box with a uniformly
randomized direction per event.

## Physics

`G4EmDNAPhysics_option4` is used for the electromagnetic/DNA physics constructor
together with `G4EmDNAChemistry_option3` for the chemistry constructor.
The time-step model can be configured via the macro:

```
/process/chem/TimeStepModel IRT_syn
/scheduler/endTime 1 s
```

## Counters

Counters are defined and registered in the `ActionInitialization::BuildMoleculeCounters()`
method, which is called for both master and worker threads (when chemistry is active).

By default, the molecule counter manager is configured to:
* Reset counters before each event
* Accumulate worker counters into the master instance

Two `G4MesoscopicMoleculeCounter` instances are registered:

__Counter "Molecules":__
* Verbosity level 1
* Ignores H₂O (solvent)
* Does **not** record mesh (voxel) data — yields total molecule counts per time
* Dumped to `stdout` at the end of the run by `RunAction::EndOfRunAction()`

__Counter "SpatialMolecules":__
* Verbosity level 2
* Ignores H₂O (solvent)
* `SetRecordMeshData(true)` — records spatially-resolved (per-voxel) counts
* No output configured for now since the additional index values of (Resolution, Lin Idx) are non trivial

## Scorer

A `G4MesoscopicMoleculeCounterScorer` named "MoleculeCounts" is registered as a
sensitive detector scorer on the world volume (via `DetectorConstruction::ConstructSDandField()`).
It is linked to the "Molecules" counter and records molecule counts at the following
discrete time points:

| Time |
|------|
| 1 ps |
| 1 ns |
| 10 ns |
| 100 ns |
| 1 µs |
| 2 µs |
| 5 µs |
| 10 µs |
| 100 µs |
| 1 s |

At end of run the scorer writes its data via `G4AnalysisManager` (ntuple columns:
`Time__ps_`, `Molecule_Count`, `Molecule_Name`).

## Run & Event Actions

The user **must** provide a `UserEventAction` and `UserRunAction` that forward
`(Begin|End)Of(Event|Run)Action` calls to `G4DNAChemistryManager::Instance()`.
See `EventAction.hh` and `RunAction.(hh|cc)` for the required pattern.

A `TimeStepAction` wrapping the `ChemistryWorld` is installed on `G4Scheduler`
to drive the mesoscopic IRT chemistry step.

## Execute the code by running:

```
./mesoscopic [mesoscopic.in]
```

**Output:** The "Molecules" counter is dumped to `stdout` at the end of each run
by `RunAction::EndOfRunAction()`. The scorer ntuple is written by the
`G4AnalysisManager` to the configured output file.
