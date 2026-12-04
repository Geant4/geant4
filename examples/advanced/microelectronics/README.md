# Geant4 Microelectronics Example

## Corresponding Authors

- M. Raine, CEA, DAM, DIF, F-91297 Arpajon, France
- D. Lambert, CEA, DAM, DIF, F-91297 Arpajon, France
- C. Inguimbert, ONERA, 2 avenue Edouard Belin, BP 74025, 31055 Toulouse, France
- Q. Gibaru, ONERA, 2 avenue Edouard Belin, BP 74025, 31055 Toulouse, France

**Emails:**

- [melanie.raine@cea.fr](mailto:melanie.raine@cea.fr)
- [damien.lambert@cea.fr](mailto:damien.lambert@cea.fr)
- [christophe.Inguimbert@onera.fr](mailto:christophe.Inguimbert@onera.fr)
- [Quentin.Gibaru@onera.fr](mailto:Quentin.Gibaru@onera.fr)

## 0. Introduction

The Microelectronics example simulates the track of a 5 MeV proton in silicon.

Geant4 standard electromagnetic models are used in the world volume, while Geant4-MicroElec models are used in a target volume declared as a region.

## 1. Geometry Setup

By default, the geometry consists of a silicon world volume shaped as a cube with a side length of 2 µm. It contains a smaller cubic silicon target with a volume of 1 µm³.

The target material can be changed and simulated using `G4MicroElecPhysics` processes.

## 2. Setup

Ensure that the installed G4EMLOW database is version 7.16 or later.

Set the following variable to `1`:

```
G4ANALYSIS_USE
```

Compile the code using CMake:

```
mkdir microelectronics-build
cd microelectronics-build
cmake -DGeant4_DIR=/your_path/geant4-install/ $PATHTOMICROELECEXAMPLE/microelectronics
make
```

The example supports multithreading. However, the current configuration uses one thread because of the memory consumption of the new MicroElec models.

## 3. How to Run the Example

To run in interactive mode:

```
./microelectronics
```

The `microelectronics.mac` macro is executed by default.

To enable visualisation, uncomment the following line in the macro:

```
/control/execute vis.mac
```

The new MicroElec models are used by default. To use only the silicon MicroElec models, run:

```
./microelectronics -onlySi
```

Alternatively, specify the macro explicitly:

```
./microelectronics microelectronics.mac -onlySi
```

The target material can be changed by uncommenting a `/microelectronics/det/setMat` command in the `.mac` file.

Supported materials include:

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

- How to use the `G4MicroElecPhysics` and `G4MicroElecSiPhysics` processes.
- How to assign names to these processes.
- How to combine them with standard electromagnetic physics.

A simple electron-capture process is also provided to stop electrons below a selected energy threshold defined in the physics list.

Relevant implementation files are:

- `G4MicroElecSiPhysics.cc`, containing the previous silicon MicroElec models.
- `G4MicroElecPhysics.cc`, containing the new MicroElec models.

## 5. Simulation Output and Result Analysis

The simulation produces:

```
microelectronics.root
```

For every simulation step, the file contains:

- Particle type.
- Process type.
- Track position in nanometres.
- Energy deposited during the step in electronvolts.
- Step length in nanometres.
- Total energy loss during the step in electronvolts.

The output can be analysed using the supplied ROOT macro:

```
plot.C
```

To run the analysis:

1. Ensure that ROOT is installed.
2. Move to the `microelectronics` directory.
3. Start ROOT:

```
root
```

4. From the ROOT session, execute:

```
.X plot.C
```

Alternatively, run the macro directly:

```
root plot.C
```

### Particle Codes

| Particle | Code |
|---|---:|
| Electron, `e-` | 1 |
| Proton | 2 |
| Ion | 3 |

### Process Codes

| Process | Code |
|---|---:|
| `e-_G4MicroElecElastic` | 11 |
| `e-_G4MicroElecInelastic` | 12 |
| `eCapture` | 13 |
| `p_G4MicroElecInelastic` | 14 |
| `ion_G4MicroElecInelastic` | 15 |
| `hIoni` | 16 |
| `eIoni` | 17 |
| `e-_G4LOPhononScattering` | 19 |
| `e-_G4MicroElecSurface` | 20 |
| `alpha_G4Dielectrics` | 21 |
| `ion_G4Dielectrics` | 22 |

The naming scheme used in the ROOT plots is defined in `SteppingAction.cc`.

## Contact

For enquiries, contact one of the corresponding authors listed above.
