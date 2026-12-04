# medical_linac

## Authors and Contributors

This application was developed by Geant4 users **Silvia Pozzi** and **Barbara Caccia**, with the support of **Carlo Mancini Terracciano**.

Past contributors include:

- Claudio Andenna
- Pablo Cirrone
- Alessandro Occhigrossi
- S. Guatelli
- Michela Piergentili, with the support of M. G. Pia and Franca Foppiano

### Affiliations

- Istituto Superiore di Sanità and INFN Roma, Italy
- Physics Department, Sapienza University of Rome and INFN Roma, Italy
- LNS-INFN Catania, Italy
- University of Wollongong, Australia
- INAIL DIPIA, formerly ISPESL, and INFN Roma, gruppo collegato Sanità, Italy

## Brief Description

This example is a substantial update of the previous `medlinac` version. It is based on a medical accelerator used in an intercomparison exercise managed by Working Group 6, Computational Dosimetry, of the EURADOS network.

The reference document is B. Caccia et al., *A Model Validation Scheme for Monte Carlo Simulations of a Medical Linear Accelerator: Geometrical Description and Dosimetric Data Used in the “Linac Action”*:

[EURADOS Report 2020-05](https://eurados.sckcen.be/sites/eurados/files/uploads/Report-Publications/Reports/2020/EURADOS%20Report%202020-05.pdf)

The medical accelerator is a **GE Saturn 43 LINAC** operated in photon mode with:

- **Acceleration voltage:** 12 MV
- **Field size:** 10 × 10 cm² at the standard working distance
- **Phantom:** Cubic PMMA water tank, 40 × 40 × 40 cm³, filled with distilled water
- **Front PMMA wall thickness:** 4 mm
- **Other PMMA wall thicknesses:** 15 mm
- **Distance from the target source point to the external entrance window of the water phantom:** 90 cm

Experimental dosimetric data are available for comparison with the simulation results.

## Package Contents

The example package contains:

- Source directories: `src`, `include`, and `macros`
- `CMakeLists.txt`
- `README.txt`
- `main.cc`

## 1. Experimental Setup

The simulated elements are:

1. An electron source, with the beam directed along the z-axis.
2. A target.
3. A primary collimator.
4. A vacuum window.
5. A flattening filter.
6. An ionisation chamber.
7. Movable secondary collimators, or jaws.
8. A cubic water-filled phantom.

## 2. How to Run the Example

Run the example using:

```
run.mac
```

## 4. Physics

The `PhysicsList` class allows physics models to be activated through the macro file.

The default model is:

```
G4EmStandardPhysics_option3
```

## 5. Simulation Output

The output of the `medlinac` example is generated using the Geant4 command-based scorer:

```
doseDeposit
```

## 6. Main Differences from the Previous ML2 Release

The main updates are:

- Implementation of multithreading.
- Use of a realistic medical accelerator geometry.
- Inclusion of experimental dose-profile and percentage-depth-dose data for comparison with the simulation results.

## 7. Contacts

For questions, updates, or modifications, contact:

- **Silvia Pozzi:** [silvia.pozzi@iss.it](mailto:silvia.pozzi@iss.it)
- **Barbara Caccia:** [barbara.caccia@iss.it](mailto:barbara.caccia@iss.it)

**Institution:** Istituto Superiore di Sanità and INFN Roma, Italy
**Address:** Viale Regina Elena 299, 00161 Roma, Italy
