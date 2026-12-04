# Geant4: An Object-Oriented Toolkit for Simulation in HEP

## purgin_magnet

**Author:** S. Larsson
**Date:** May 2004

## Acknowledgements

Acknowledgements to the Geant4 Collaboration, in particular to J. Apostolakis, J. Generowicz, G. Folger, Vladimir Ivanchenko, M. G. Pia, and S. Guatelli.

## 0. Introduction

This example simulates electrons travelling through a three-dimensional magnetic field.

The Purging Magnet example is an application of Geant4 in a medical environment. It simulates a strong purging magnet in a treatment head. The geometry is highly simplified.

The main purpose of the example is to implement an external magnetic-field grid and verify whether electron deviations agree with the expected values for this field.

Particle position, energy, and momentum are collected in a measurement volume. The data are stored in a CSV file. ROOT or XML output can be selected by changing the default `G4AnalysisManager` file type in:

```
PurgMagRunAction::Book()
```

The example has been migrated to `G4RunManagerFactory`.

## 1. Setting Up the Environment Variables

The following environment variable must be set:

- `G4LEDATA`: Path to the low-energy database.

The detailed three-dimensional field map can be downloaded from:

[http://cern.ch/geant4-data/datasets/PurgMag3D.TABLE.gz](http://cern.ch/geant4-data/datasets/PurgMag3D.TABLE.gz)

## 2. How to Run the Example

- Run the `PurgMag` executable.
- Ensure that `PurgMag.TABLE` is available in the current directory.
- Use `vis.mac` for visualisation.
- Both interactive and batch modes are supported. Interactive mode is the default.

To run a specified number of events in interactive mode, enter the following commands at the `idle>` prompt:

```
run/beamOn NumberOfEvents
exit
```

Simulation histogram output is stored in:

- `purgmag_101.csv`: electrons
- `purgmag_102.csv`: gamma rays
- `purgmag_103.csv`: positrons

The corresponding ntuples contain:

1. Position, energy, and momentum for electrons.
2. Position, energy, and momentum for photons. This is not required in the current example but may be used in future development.
3. Position, energy, and momentum for positrons. This is not required in the current example but may be used in future development.

A default visualisation macro, `vis.mac`, is loaded automatically before interactive runs. From the build directory, execute:

```
./PurgMag
```

The program runs `vis.mac` before displaying the interactive prompt.

## 3. Detector Description

The detector consists of a measurement volume. All particles entering this volume are scored.

## 4. Physics Processes

This example uses the standard electromagnetic processes.

## 5. Particle Generator

`PurgMagPrimaryGeneratorAction` defines the initial track state as follows:

- **Particle:** Electron
- **Energy:** 50 MeV
- **Starting position:** `(0, 0, 15 cm)`
- **Momentum direction:** `(0, 0, -1)`

## 6. Geometry and Materials

The world volume consists of vacuum to minimise electron interactions with the surrounding medium.

The purging magnet is implemented as a three-dimensional grid of magnetic-field values and is represented geometrically by an iron pole gap. The measurement volume also contains vacuum.

The magnetic field is interpolated using simple linear interpolation in two dimensions: `z` and `rho`.

## 7. Comparison

The magnetic field was designed using the OPERA 3D package, an electromagnetic finite-element and finite-difference analysis tool.

The deviation in the y direction, represented by `ey` in ntuple 1, was also calculated using the OPERA 3D TOSCA module for comparison:

- **TOSCA:** 35.112 cm
- **Geant4:** 35.170 cm, updated after `PurgMag.pdf`

Additional information about the setup and geometry is available in:

```
PurgMag.pdf
```
