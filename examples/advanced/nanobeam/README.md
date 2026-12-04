# Geant4 Nanobeam Example

## Corresponding Author

**S. Incerti et al.**
Centre d'Etudes Nucleaires de Bordeaux-Gradignan (CENBG), IN2P3 / CNRS / Bordeaux 1 University, 33175 Gradignan, France
**Email:** [incerti@cenbg.in2p3.fr](mailto:incerti@cenbg.in2p3.fr)

## 1. Introduction

The Nanobeam example simulates the beam optics of the nanobeam line installed at the AIFIRA electrostatic accelerator facility at CENBG in Bordeaux-Gradignan, France.

More information about the facility is available at [CENBG](http://www.cenbg.in2p3.fr/).

The code can be used to calculate:

1. Intrinsic aberration coefficients of the nanobeam line.
2. The beam image from a realistic primary-emittance distribution.
3. Grid-shadow images.

Three quadrupole-field models are available:

- A simple square-field model.
- A three-dimensional mesh-field model computed with OPERA3D.
- An analytical model based on Enge's model.

## 2. Geometry Setup

The complete magnetic configuration of the nanobeam line is simulated. It consists of a doublet and a triplet formed by five Oxford Microbeams Ltd. OM50 quadrupoles.

Further details about the experimental setup and its Geant4 simulation are available in the following publications:

- F. Andersson, Ph. Barberet, S. Incerti, and Ph. Moretto, “A Detailed Ray-Tracing Simulation of the High Resolution Microbeam at the AIFIRA Facility,” *Nuclear Instruments and Methods in Physics Research Section B*, vol. 266, pp. 1653–1658, 2008.
- S. Incerti, Q. Zhang, F. Andersson, Ph. Moretto, G. W. Grime, M. J. Merchant, D. T. Nguyen, C. Habchi, T. Pouthier, and H. Seznec, “Monte Carlo Simulation of the CENBG Microbeam and Nanobeam Lines with the Geant4 Toolkit,” *Nuclear Instruments and Methods in Physics Research Section B*, vol. 260, pp. 20–27, 2007.
- S. Incerti, C. Habchi, Ph. Moretto, J. Olivier, and H. Seznec, “Geant4 Simulation of the New CENBG Micro and Nano Probes Facility,” *Nuclear Instruments and Methods in Physics Research Section B*, vol. 249, pp. 738–742, 2006.
- S. Incerti et al., “A Comparison of Ray-Tracing Software for the Design of Quadrupole Microbeam Systems,” *Nuclear Instruments and Methods in Physics Research Section B*, vol. 231, pp. 76–85, 2005.

## 3. Visualisation

Visualisation has not been implemented.

## 4. How to Run the Example

The Geant4 installation must be compiled with the full version of the CLHEP library, which supports matrix operations.

Compile the code using CMake and run:

```
./nanobeam
```

The `default.mac` macro is read automatically.

Several macro files are provided in the `./macros` directory.

### Intrinsic Aberration Coefficients

- `coef-square.mac`: Square magnetic-field model.
- `coef-map.mac`: Three-dimensional map magnetic-field model.
- `coef-enge.mac`: Enge analytical field model.

### Beam Image with Realistic Emittance

- `image-square.mac`: Square magnetic-field model. This is equivalent to `default.mac`.
- `image-map.mac`: Three-dimensional map magnetic-field model.
- `image-enge.mac`: Enge analytical field model.

### Grid-Shadow Images

- `grid-square.mac`: Square magnetic-field model.
- `grid-map.mac`: Three-dimensional map magnetic-field model.
- `grid-enge.mac`: Enge analytical field model.

To run macros containing `map` in their filename, copy `OM50.grid` into the directory from which `./nanobeam` is executed.

The code can run in multithreaded mode for high-statistics image simulations. Do not use multithreading to calculate aberration coefficients, because only 32 rays are generated.

Multithreading can be enabled or disabled in:

```
nanobeam.cc
```

## 5. Physics

The example uses protons with energies fluctuating around 3 MeV.

Standard electromagnetic processes are enabled by default through the `G4EmStandardPhysics` physics builder, including the `G4StepLimiter` process.

## 6. Simulation Output and Result Analysis

All results are stored in:

```
nanobeam.root
```

The results can be displayed using the supplied ROOT macro:

```
plot.C
```

To perform the analysis:

1. Ensure that ROOT is installed.
2. Move to the directory containing the generated ROOT output files.
3. Copy `plot.C` into that directory.
4. Start ROOT:

```
root
```

5. From the ROOT session, execute:

```
.X plot.C
```

Alternatively, run the macro directly:

```
root plot.C
```

The macro displays:

- The beam profile along the nanobeam line, available only when calculating intrinsic coefficients.
- The beam image, Y versus X, at the target.
- The beam emittance, THETA versus X and PHI versus Y, at the target.
- The grid-shadow image, when enabled.

Output ntuples can also be written as XML or CSV files by changing the default `G4AnalysisManager` file type in:

```
RunAction::BeginOfRunAction()
```

## Contact

For enquiries, contact [incerti@cenbg.in2p3.fr](mailto:incerti@cenbg.in2p3.fr).
