# Geant4 X-Ray Telescope Example

## Introduction

XrayTel is an advanced Geant4 example based on a realistic simulation of an X-ray Telescope. It is based on work carried out by a team of Geant4 experts to simulate the interaction between X-ray Telescopes XMM-Newton and Chandra with low energy protons present in the orbital radiation background. The X-ray mirrors are designed to collect X-ray photons at grazing-incidence angles and focus them onto detectors at the focal plane. However, this mechanism also seems to work for low energy protons which, if they reach the detectors in sufficient numbers, can cause damage.

In this example, the geometry has been simplified by using a single mirror shell and no baffles, but all the dimensions and materials are realistic.

The aim of this advanced example is to illustrate the use of advanced GUI, visualisation, particle generation and analysis schemes available in Geant4:

- Macros are provided to display the geometry and particle tracks with OpenGL, DAWN Postscript or VRML visualisation.
- The generation of particles is done via the new General Particle Source.
- Histogramming facilities are available through the G4AnalysisManager tools.

In order to be able to use any of these packages, prior installation is necessary and a number of environment variables will have to be set.

> **Note:** The geometry is refreshed on the viewer at the beginning of each run, but the tracks are plotted only when an interesting event occurs. This is the case for only about 1 in every 10^4 events.

## 2. Run

To execute a sample simulation with visualisation of proton tracks reaching the detector, run:

```
XrayTel
```

Then execute the command:

```
/control/execute test.mac
```

To enable visualisation, uncomment one line from `test.mac`:

```
/control/execute vis.mac
```

If the analysis options are set, histograms will be created automatically, together with the corresponding files.

A one-dimensional histogram will display the energy distribution of the protons that reach the detector at the end of the run.

## 3. Detector Description

The telescope and detector geometry is defined in:

```
XrayTelDetectorConstruction.cc
```

## 4. Physics Processes

The physics processes are defined in:

```
XrayTelPhysicsList.cc
```

The main process in this example is `G4hMultipleScattering`, which describes proton scattering off the mirror surfaces.

## 5. Event Generation

Event generation is performed using the new General Particle Source. Documentation is available at:

[General Particle Source documentation](http://reat.space.qinetiq.com/gps/)

## 6. Analysis

Relevant information from the simulation is processed in the `XrayTelAnalysis` class and saved, through the `G4AnalysisManager` interface, to histograms and tuples.

The output file is written in ROOT format, but it is possible to switch easily to XML, CSV or HDF5 by changing the default `G4AnalysisManager` file type in:

```
XrayTelAnalysis::book()
```

No external software is required, except when using HDF5.
