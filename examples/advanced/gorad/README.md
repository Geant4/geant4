
# GORAD - Geant4 Open-source Radiation Analysis and Design

First release : September 2020
Second release : November 2026
Author : Makoto Asai (SLAC and JLAB)

## Introduction

***GORAD*** (Geant4 Open-sourced Radiation Analysis and Design) is meant to be
a turn-key application for radiation analysis built on top of Geant4.
Simulation geometry should be provided in the form of GDML.
***GORAD*** is controlled by UI commands, and it works both in interactive mode
(Qt window recommended) and in batch mode with an input macro file.

Geant4 must be installed in multithreading mode and GDML interface
enabled. Geant4 GDML interface requires Xerces-C++. Please refer to
[the Geant4 installation guide](https://geant4-userdoc.web.cern.ch/UsersGuides/InstallationGuide/html/index.html)
for enabling these options.

## Building and running ***GORAD***

To compile and run ***GORAD***, all the Geant4 environment variables must be
properly set. Use the shell script in the Geant4 installation directory.
Compilation of ***GORAD*** requires cmake and make same as the compilation of
Geant4 itself.

```
$ source $G4INSTALL/bin/geant4.(c)sh
$ cmake .
$ make -f Makefile
```

To run ***GORAD*** in interactive mode,

```
$ ./gorad
```

and then, in the keyboard input field, type

```
/control/execute <macroFile>
```

The user may also use any UI commands shown in the left side menu of the
Qt window.

To run ***GORAD*** in batch mode,

```
$ ./gorad <macroFIle>
```

## Sample macro files

***GORAD*** comes with two sample macro files. These macro files can be used
for both interactive mode and batch mode.

### run.mac

It uses a simple cone-shaped geometry (simpleCone.gdml) and
[King Solar Proton Fluence model](https://doi.org/10.2514/3.62088).
It employs both primary particle generation biasing and geometry
importance biasing. This sample macro file defines a probe filled by
water located at the center of the world volume with dose and flux
scorers.

If this sample macro file is used in interactive mode, it sets up
visualization (through vis.mac). After executing this sample macro, the
user can start an event loop with `/run/beamOn` command.

If this sample macro file is used in batch mode, it defines 4 histograms.
After the event loop, These histograms are dumped to corresponding files
and also plotted to a Postscript file. Scores of the dose and flux scorers
are also dumped into an output file. In batch mode, this macro executes
one million events.

### Iodine125.mac

It uses a simplified Iodine-125 Brachytherapy seed geometry
(Iodine125Source.gdml). It defines a radioactive volume source. Primary
vertex position is uniformly sampled within the specified volume.
This sample macro file defines both a scoring mesh to score particle
flux and dose deposition distribution and a probe scorer to create
an output phase-space file for tracks passing through the probe volume.

If this sample macro file is used in interactive mode, it sets up
visualization (through vis.mac) and runs 1000 events. After the event
loop, dose deposition distribution is visualized.

If this sample macro file is used in batch mode, it runs with one
million events. After the evnet loop, scores are dumped into a file
and also a phase-space file is created.

## ***GORAD*** manual and additional GDML file

Details of the sample macro files and available alternative commands are
described in [the ***GORAD*** manual](https://www.geant4.org/docs/advanced_examples_doc/example_gorad).
Also, additional sample GDML file of partial and simplified Orion Spacecraft
is available at the same URL. This Orion geometry is a sample input and it is not
mandatory to execute ***GORAD***.

## Known warning messages while processing a GDML file

If the input GDML file uses some material names defined in G4NISTManager,
these names are unrecognizable by the GDML perser itself and cause
warning messages. For example

```
G4GDML: VALIDATION ERROR! ID attribute 'G4_AIR' is referenced but was
        never declared at line: XX
```

These messages are harmless and these materials are properly interpreted
once they are set to G4LogicalVolume.

## Acknowledgements

Development of ***GORAD*** is funded by NASA Johnson Space Center (JSC) under
the contract NNJ15HK11B and DOE SBIR under the contract DE-SC0020720.
