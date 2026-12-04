# Geant4: An Object-Oriented Toolkit for Simulation in HEP

## Xray_TESdetector

**Authors:** P. Dondero (1), R. Stanzani (1)
**Date:** December 2022

1. Swhard S.r.l., Genoa (GE), Italy.

## Contacts

- [paolo.dondero@cern.ch](mailto:paolo.dondero@cern.ch)
- [ronny.stanzani@cern.ch](mailto:ronny.stanzani@cern.ch)

## Acknowledgements

This example was developed within the ESA AREMBES Project, Contract No. 4000116655/16/NL/BW. It is a reduced-mass model of the Athena X-IFU instrument based on an early configuration that is no longer applicable for evaluation purposes. Simone Lotti provided the simplified mass model and background derived from those used in reference [1].

## Overview

`Xray_TESdetector` is an example of the application of Geant4 in a space environment. It represents an X-ray detector derived from the X-IFU, the X-ray spectrometer designed and developed by the European Space Agency (ESA) for use on the ATHENA telescope.

The detector is a transition-edge sensor (TES) composed of 317 bismuth pixels arranged in a hexagonal shape. Its setup includes different layers of shielding, filters, and support.

The main purpose of the simulation is to estimate the particle-radiation background impacting the detector. To optimise execution time, only particle steps satisfying specific conditions, such as hitting selected volumes close to the detector, are stored in a `.root` file [2].

An example of ROOT-based analysis of the output file is included:

```
./analysis/analysis.C
```

It can be used to obtain basic plots and histograms.

`Xray_TESdetector` implements the Space Physics List (SPL), a physics list dedicated to space-radiation interactions and developed within the ESA AREMBES Project for the ATHENA mission.

Technically, this example demonstrates how to manage a complex geometry obtained using advanced detector-construction features, including Boolean operations and parameterisation. It also shows how to optimise simulation execution time and output size by selectively saving data according to combined conditions such as position, event ID, and process name.

> **Note:** In a multiple-run session, the final run always overwrites the ROOT file.

## 1. Geometry Definition

The geometry consists of a simplified version of the X-IFU detector and includes:

- The TES array, backscattering detector (BSC), and anti-coincidence detector (ACD).
- Structural elements supporting the detector, such as the cage underneath it.
- Thermal shielding.
- Structural elements of the cryostat chamber.
- A hollow aluminium sphere representing the satellite.

### Detector Parameters

- **Detector thickness:** 3 µm
- **Number of pixels:** 317
- **Detector shape:** Regular hexagon
- **Hexagon apothem:** 8.593 mm

The default geometry is constructed in the `DetectorConstruction` class. Alternatively, a GDML file is provided:

```
xray_TESdetector.gdml
```

The position of each pixel is defined by a list of `(x, y)` coordinates contained in:

```
pixelpos.txt
```

## 2. Particle Source

The radiation field consists of galactic cosmic-ray (GCR) protons with a flux estimated for the L1/L2 Lagrange points, as described in reference [1].

The energies range from 10 MeV to 100 GeV. Particles are generated isotropically on the surface of a sphere surrounding the geometry and launched randomly toward its interior.

The detector is positioned at the centre of the sphere. The sphere radius is selected to avoid intersections with geometry elements.

## 3. Physics List

This example implements a dedicated Space Physics List developed within the ESA AREMBES Project. It was designed with a focus on ATHENA physics processes but contains high-precision models that can also be used in more general space applications.

The physics list combines a custom electromagnetic component with the QBBC hadronic physics list.

In volumes near the detector, where high precision in the scattering description is required, the Single Scattering (SS) model is recommended. Its use is demonstrated in `run01.mac` through the `SetEmRegion` command.

Using SS only in selected regions reduces CPU consumption in most volumes while preserving high accuracy near the detector.

The default production cut for all volumes is 1 mm.

## 4. How to Run the Example

Compile the code and run the example in batch mode using the macro file.

To launch it with `DetectorConstruction`:

```
./XrayTESdetector run01.mac
```

To launch it using the provided GDML file:

```
./XrayTESdetector run02.mac
```

The Geant4 multithreading capability is enabled by default. The desired number of threads can be specified in `run01.mac` using:

```
/run/numberOfThreads
```

## 5. Stepping

Within the `SteppingAction` class, relevant information about the particle state is stored in tuples [2] defined in the `HistoManager` class.

The tuples contain:

1. Event ID
2. Volume name
3. Track ID
4. Coordinates `(x, y, z)`
5. Angles `(theta, phi)`
6. Parent ID
7. Pixel number from the TES array
8. Step energy deposit
9. Step number
10. Initial kinetic energy
11. Kinetic energy
12. Particle name
13. Pre-step and post-step names
14. Creator-process name

Tuples are filled in two cases:

- When a new particle is generated, including both primary and secondary particles.
- When particles reach the volumes close to the detector or the detector itself.

## 6. Analysis

`Xray_TESdetector` provides an example analysis macro, `analysis.C`, with several predefined histograms:

- Average energy deposit per pixel, 1D.
- Energy deposit on the detector, 2D.
- Particle count per pixel, 1D.
- Spectra of primary particles on the detector, 1D.
- Total spectra on the detector, 1D.
- Particle distribution on the detector, 1D.

The first three histograms provide a qualitative assessment of how interactions are distributed across the detector pixels and of the average energy deposit per pixel and particle. The two-dimensional energy-deposit histogram reproduces the detector shape in the XY plane.

The spectrum histograms provide information about:

- The initial particle energies at launch or generation.
- The energy deposited in the detector.
- The particle energy during the step immediately before impact on a pixel.

This information provides a starting point for assessing the composition and intensity of the detector background and for optimising detector shielding and background-rejection techniques.

Histograms are managed by:

```
analysis.C
```

## 7. Visualisation

The visualisation manager is configured through the `G4VisExecutive` class in the `main()` function of:

```
xray_TESdetector.cc
```

Drawing is initialised through a set of `/vis/` commands in:

```
vis.mac
```

This macro is read automatically by the main function when the example is run in interactive mode.

## References

1. S. Lotti, S. Molendi, C. Macculi, V. Fioretti, L. Piro et al., “Review of the Particle Background of the Athena X-IFU Instrument,” *The Astrophysical Journal*, 2021.
2. R. Brun et al., *The ROOT Users Guide*, CERN, 2003. [http://root.cern](http://root.cern)
