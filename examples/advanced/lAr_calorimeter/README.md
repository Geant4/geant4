# Geant4: An Object-Oriented Toolkit for Simulation in HEP

## lArCal

This example simulates the Forward Liquid Argon Calorimeter (FCAL) of the ATLAS detector at the LHC. The purpose of the FCAL is to provide an accurate determination of missing energy at very small angles relative to the beam direction.

## 1. Geometry Definition

The liquid-argon calorimeter consists of three modules with the same nominal outer dimensions:

1. An electromagnetic module made of copper.
2. A first hadronic module made of tungsten alloy.
3. A second hadronic module made of tungsten alloy.

The module parameters are defined in:

- `FCALEMModuleParameters.input`
- `FCALHadModuleParameters.input`

The package also contains the `FCALTestbemSetup` class. Its geometry is defined in:

```
FCALTestbeamSetupParameters.input
```

These files contain details about the radii, lengths, and angles of the different components.

## 2. Event and Primary Generator

The primary event consists of a single particle striking the geometry perpendicular to the entrance face.

The `FCALPrimaryGeneratorAction` class defines the particle type and its energy. By default, the primary particle is a 20 GeV electron.

These parameters can be changed using `ParticleGun` commands in the macros supplied with the example.

The `data-tracks` subdirectory contains particle kinematics files for the following energies:

- 20 GeV
- 40 GeV
- 60 GeV
- 80 GeV
- 120 GeV
- 200 GeV

For each event, these files contain the variables:

- `X`, `Y`, and `Z`
- `cosX`, `cosY`, and `cosZ`

A run consists of a set of events.

## 3. Visualisation

The visualisation manager is configured in `main()`.

Initialise the drawing by executing:

```
/control/execute vis.mac
```

The default detector view is transverse to the geometry.

Particle tracks are drawn at the end of each event and erased at the end of the run. The particle-drawing configuration can be changed in the `TBEVentActionMessenger` class.

## 4. Physics

Four physics lists are available:

- `QGSP`
- `LHEP`
- `QGSC`
- `QGSP_BIC_EMY`

`QGSP_BIC_EMY` is selected by default, allowing the low-energy electromagnetic models to be tested.

To change the physics list, comment or uncomment the relevant line in:

```
lArCal.cc
```

Search for the keyword:

```
***LOOKHERE***
```

## 5. How to Start

Compile and link the example to generate the executable:

```
cd geant4/examples/advanced/lAr_calorimeter
gmake
```

Run the program in batch mode using a macro file:

```
lArCal prerunlArcal.mac
```

Run interactively with visualisation:

```
lArCal
```

At the interactive prompt, enter commands and exit with:

```
Idle> exit
```

## 6. Histograms

Analysis is performed using the histogramming tools provided by Geant4. No external dependencies are required.

The example produces four histograms in:

```
fcal.root
```

The histograms are:

1. **Histo1:** Number of tracks leaving the world volume.
2. **Histo2:** Number of secondary particles.
3. **Histo3:** Total energy deposited in the electromagnetic module, in MeV.
4. **Histo4:** Total energy deposited in the hadronic module, in MeV.

Their definitions are available in:

```
FCALRunAction.cc
```

Histograms are saved in ROOT format by default. XML output can be selected by changing the default `G4AnalysisManager` file type in the `FCALRunAction` constructor.
