# Geant4 Microelec-SEY Example

## Corresponding Authors

- C. Inguimbert, ONERA, 2 avenue Edouard Belin, BP 74025, 31055 Toulouse, France
- Q. Gibaru, ONERA, 2 avenue Edouard Belin, BP 74025, 31055 Toulouse, France
- P. Caron, ONERA, 2 avenue Edouard Belin, BP 74025, 31055 Toulouse, France
- M. Raine, CEA, DAM, DIF, F-91297 Arpajon, France
- D. Lambert, CEA, DAM, DIF, F-91297 Arpajon, France

**Emails:**

- [melanie.raine@cea.fr](mailto:melanie.raine@cea.fr)
- [damien.lambert@cea.fr](mailto:damien.lambert@cea.fr)
- [christophe.Inguimbert@onera.fr](mailto:christophe.Inguimbert@onera.fr)
- [Quentin.Gibaru@onera.fr](mailto:Quentin.Gibaru@onera.fr)
- [Pablo.Caron@onera.fr](mailto:Pablo.Caron@onera.fr)

## 0. Introduction

The Microelec-SEY example simulates incident electrons with energies from 10 eV to 10 keV passing through a stack of six layers. The thickness and material of each layer can be defined by the user.

A spherical detector surrounding the entire geometry counts the electrons re-emitted by the irradiated surface. The resulting secondary-electron yield is written to a CSV file as a function of incident energy.

## 1. Geometry Setup

The geometry consists of:

- One surface layer.
- Four intermediate layers.
- One substrate.

By default, all layers are made of silicon. The world volume and surrounding detector are vacuum.

The layers are modelled as slabs. By default, the substrate is a cube with a side length of 1 mm. It is topped by four intermediate layers and one surface layer with the same lateral dimensions and a thickness of 100 nm each.

The radius of the spherical detector and the dimensions of the world volume are defined automatically.

## 2. Setup

Ensure that the installed G4EMLOW database is version 7.16 or later.

Set the following variable to `1`:

```
G4ANALYSIS_USE
```

Compile the code using CMake:

```
mkdir Microelec-SEY-build
cd Microelec-SEY-build
cmake -DGeant4_DIR=/your_path/geant4-install/ $PATHTOMICROELECEXAMPLE/Microelec-SEY
make
```

The example supports multithreaded execution.

## 3. How to Run the Example

To run in interactive mode:

```
./Microelec-SEY
```

The `Microelec-SEY.mac` macro is executed by default.

To enable visualisation, uncomment one of the following lines in the macro:

```
/control/execute vis.mac
/control/execute vis-win.mac
```

The new MicroElec models are used by default.

The target material can be selected in the macro command file. Supported materials include:

- `G4_Ag`
- `G4_Al`
- `G4_C`
- `G4_Cu`
- `G4_Ge`
- `G4_KAPTON`
- `G4_Ni`
- `G4_Si`
- `G4_SILICON_DIOXIDE`
- `G4_Ti`
- `G4_W`

## 4. Physics

This example demonstrates:

- How to use `G4MicroElecPhysics` processes.
- How to assign names to the processes.
- How to combine MicroElec processes with standard electromagnetic physics.
- How to model low-energy electron transport from approximately 1 eV to 10 keV.

A simple electron-capture process is also provided to stop electrons below a selected energy threshold defined in the physics list.

## 5. Simulation Output and Result Analysis

By default, the example runs over a set of incident energies defined in the `.mac` file under the `Energy Loop` configuration section.

The number of electrons is defined in:

```
loop_ekin.mac
```

The default is 3,000 electrons per incident energy.

The simulation produces:

```
SEY_nt_data.csv
```

The output columns are:

| Column | Quantity | Definition |
|---:|---|---|
| 1 | Incident energy | Incident-electron energy in eV |
| 2 | Total emission yield, TEY | Total counted electrons divided by the number of incident electrons |
| 3 | Secondary emission yield, SEY | Counted secondary electrons divided by the number of incident electrons |
| 4 | Backscattered emission yield, BEY | Counted incident electrons divided by the number of incident electrons |
| 5 | Secondary yield above 50 eV | Counted secondary electrons with energy above 50 eV divided by the number of incident electrons |

All yield quantities are dimensionless.

## Contact

For enquiries, contact one of the corresponding authors listed above.
