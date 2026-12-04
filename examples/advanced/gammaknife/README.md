# Geant4 - GAMMAKNIFE Example

## README

### Authors

**F. Romano** *(a)*

**Past Authors**

- J. Pipek (c)
- A. Varisano (b)
- G. Russo (e)
- G.A.P. Cirrone (b)
- M. Russo (e)
- G. Cuttone (b)
- M.G. Sabini (d)

### Affiliations

- (a) INFN - Sezione di Catania, Catania, Italy
- (b) INFN - Laboratori Nazionali del Sud, Catania, Italy
- (c) Faculty of Nuclear Sciences and Physical Engineering, Czech Technical University, Czech Republic
- (d) UOS Fisica Sanitaria, Ospedale Cannizzaro, Catania, Italy
- (e) Fondazione Istituto San Raffaele G.Giglio, Cefalù (Palermo), Italy

**Corresponding author:** francesco.romano@ct.infn.it

---

# Introduction

The GAMMAKNIFE example is a Geant4 application specifically developed to simulate an advanced device for Stereotactic Radiosurgery.

It reproduces a Leksell Gamma-Knife Model C currently active at the Cannizzaro Hospital in Catania.

The application simulates the source system, collimation system and a spherical phantom used for routine measurements. The deposited energy distribution is computed in a voxelized geometry using a scoring mesh.

To reduce computation time, only one source is simulated and the scoring mesh is rotated according to the angular positions of the 201 sources.

## Multithreading

```
/run/numberOfThreads <nThread>
```

## Contents

- `/src` : source files (.cc)
- `/include` : header files (.hh)
- `README`
- `MachineAngle.in`
- `defaultMacro.mac`
- `simulation.mac`

---

# Installation

The GAMMAKNIFE source is distributed with Geant4 in:

```
$G4INSTALL/examples/advanced
```

Compile the example after installing Geant4 and then execute the generated application.

---

# How to Run the Example

If no macro is specified, `defaultMacro.mac` is executed.

For a complete simulation:

```
/gammaknife/loadAngles MachineAngle.in
/gammaknife/beamOn <number-of-events>
```

---

# Primary Events Generation

- Gamma energies: 1.17 and 1.33 MeV
- Equal emission probability
- Positions sampled in a cylinder (20 mm length, 1 mm radius)
- Angular biasing within 3 degrees

GPS (General Particle Source) is used.

---

# Geometrical Set-up

The Gamma-Knife consists of a cast-iron body containing 60Co sources and the collimation system.

## Simulated Elements

- Cobalt cylindrical source (20 mm length, 1 mm radius)
- Stainless steel source covering
- First tungsten cylindrical collimator (65 mm)
- Truncated-cone lead collimator (92.5 mm)
- Final tungsten collimator (60 mm)
- Shielding structures
- Spherical water phantom

## Helmet Size

```tcl
/calorimeter/helmetSize <diameter in mm>
```

Allowed diameters:

- 4 mm
- 8 mm
- 14 mm
- 18 mm

---

# Physics

Default:

```
GammaKnifePhysicsList
```

including:

```
G4EmStandardPhysics_option3
```

Recommended:

```
QGSP_BIC_EMY
```

---

# Visualisation

Supported drivers:

- OpenGL
- DAWN
- VRML

---

# Simulation Output

Results are stored in:

```
eDep_scorer.out
```

Default mesh:

```
45 x 45 x 45 voxels
1 mm voxel size
```

---

# Contact

francesco.romano@ct.infn.it

Last modified: 02/11/2026
