# Geant4: An Object-Oriented Toolkit for Simulation in HEP

## Xray_SiliconPoreOptics

**Authors:** P. Dondero (1), R. Stanzani (1)
**Date:** April 2023

1. Swhard S.r.l., Genoa (GE), Italy.

## Contacts

- [paolo.dondero@cern.ch](mailto:paolo.dondero@cern.ch)
- [ronny.stanzani@cern.ch](mailto:ronny.stanzani@cern.ch)

## Acknowledgements

This example was developed within the ESA AREMBES Project, Contract No. 4000116655/16/NL/BW. Valentina Fioretti provided the simplified mass model described in reference [1].

## Overview

`Xray_SiliconPoreOptics` is an example of the application of Geant4 in a space environment.

The geometry represents a single reflective pore used to simulate, on a smaller scale, the effect of the millions of pores forming the mirror of the ATHENA Silicon Pore Optics (SPO), as described in reference [1].

The main purpose of the simulation is to estimate the induced residual background at the pore exit caused by proton scattering at grazing angles below 1°.

Reflection steps inside the pore and other relevant information are saved in a `.root` file for subsequent analysis [2]. To optimise execution time, only particle steps satisfying specific conditions, such as reflection length and volume name, are stored.

An example of ROOT-based analysis of the output file is included:

```
./analysis/analysis.C
```

It can be used to obtain basic data representations.

`Xray_SiliconPoreOptics` implements the Space Physics List (SPL), a physics list dedicated to space-radiation interactions and developed within the ESA AREMBES Project for the ATHENA mission.

The example demonstrates how to optimise simulation execution time and output size by selectively saving data according to combined conditions such as position, event ID, and process name.

> **Note:** In a multiple-run session, the final run always overwrites the ROOT file.

## 1. Geometry

The geometry is provided in GDML format and consists of a single silicon pore aligned with the ideal optical symmetry axis of the SPO [1], corresponding to the Z-axis of the Geant4 reference system.

### Pore Parameters

- **Length:** approximately 203.0 mm
- **Entrance size:** approximately 0.83 × 0.61 mm
- **Thickness:** 0.17 mm

Three volumes are used to save the particle state as particles pass through them:

- `DummyEntrance`
- `DummyExit`
- `DummySphere`

## 2. Input Flux

Protons with an energy of 100 keV are emitted with a cosine-law distribution from a planar surface having the same dimensions as the pore.

The source is positioned 1 mm above the entrance. Protons are generated within a cone with an aperture of ±1°, as described in reference [1].

## 3. Physics List

This example implements a dedicated Space Physics List developed within the ESA AREMBES Project. It was designed with a focus on ATHENA physics processes but contains high-precision models that can also be used in more general space applications.

The physics list combines a custom electromagnetic component with the QBBC hadronic physics list.

In addition, the `G4EmStandardSS` physics list is used to simulate single scattering inside the pore. It is assigned to a specific region through the macro file.

Using single scattering only in selected regions reduces CPU consumption in most volumes while preserving high accuracy in the regions of interest.

The default production cut for all volumes is 1 mm.

## 4. How to Run the Example

Compile the code and run `Xray_SiliconPoreOptics` in batch mode using the macro file:

```
./XraySiliconPoreOptics run01.mac
```

The Geant4 multithreading capability is enabled by default.

To specify the desired number of threads, use the following command in `run01.mac`:

```
/run/numberOfThreads
```

To display output from only one thread in the terminal, use:

```
/control/cout/ignoreThreadsExcept {THREADNUM}
```

## 5. Stepping

Within the `SteppingAction` class, relevant information about the particle state is stored in tuples [2] defined in the `HistoManager` class.

The tuples contain:

1. Event ID
2. Volume name
3. Track ID
4. Coordinates `(x, y, z)`
5. Angles `(theta, phi)`
6. Process name
7. Parent ID
8. Number of internal reflections when the particle reaches one of the dummy volumes defined above

## 6. Analysis

`Xray_SiliconPoreOptics` provides an example analysis macro, `analysis.C`, for displaying data as:

- A histogram of normalised efficiency as a function of theta and phi.
- A pie chart showing the number of reflections inside the pore.

The normalised efficiency describes the angular distribution of exiting protons, normalised to the total number of entering particles.

A proton is selected when it:

1. Enters the first volume at the pore entrance.
2. Exits from the second empty volume at the pore exit.
3. Enters the sphere on the detector side, corresponding to the hemisphere below the pore.

No interaction with the pore is required for this selection.

The pie chart reports the most probable numbers of reflections.

## 7. Visualisation

The visualisation manager is configured through the `G4VisExecutive` class in the `main()` function of:

```
xray_SiliconPoreOptics.cc
```

Drawing is initialised through a set of `/vis/` commands contained in:

```
vis.mac
```

This macro is read automatically by the main function when the example is run in interactive mode.

## References

1. V. Fioretti et al., “The Geant4 Mass Model of the ATHENA Silicon Pore Optics and Its Effect on Soft Proton Scattering,” *Space Telescopes and Instrumentation 2018: Ultraviolet to Gamma Ray*, vol. 10699, SPIE, 2018.
2. R. Brun et al., *The ROOT Users Guide*, CERN, 2003. [http://root.cern](http://root.cern)
