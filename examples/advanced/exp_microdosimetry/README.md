# Geant4 - exp_microdosimetry example


The exp_microdosimetry example, originally named "Radioprotection", is currently developed and mantained by Susanna Guatelli (Centre For Medical Radiation Physics (CMRP), University of Wollongong, NSW, Australia) Giuliana Milluzzo and Francesco Romano (INFN - Sezione di Catania, Catania, Italy)

------------------------------------------------------------------------

Contact: susanna@uow.edu.au
	 giuliana.milluzzo@ct.infn.it
	 francesco.romano@ct.infn.it
         geant4-advanced-examples@cern.ch

------------------------------------------------------------------------

List of external collaborators:
J. Magini and G. Parisi - University of Surrey, United Kingdom
J. Davis and D. Bolst - University of Wollongong, NSW, Australia
V. Conte, A. Bianchi, A. Selva- INFN-Laboratori Nazionali di Legnaro, Italy
E. Corvaia - University of Palermo, INFN Sezione di Catania, Italy

-----------------------------------------------------------------


## Introduction.

The exp_microdosimetry example models different detectors for microdosimetry. The example lets the user
choose between the models of a simplified diamond (1), a micro-diamond (2), a simplified silicon (3), a simplified silicon array/matrix (4), a silicon microdosimeter (5), a two-stage diamond detector (6)  a SiC microdosimeter (7) and a mini TEPC (8):

1) A semplified diamond microdosimeter is based on the detector developed by Prof. Anatoly Rosenfeld and his team at the Centre For Medical Radiation Physics, CMRP, University of Wollongong, NSW, Australia. The design of the device is documented in J. Davis, et al., "Characterisation of a novel diamond-based microdosimeter prototype
for radioprotection applications in space environments",IEEE Transactions on Nuclear Science,
Vol. 59, pp. 3110-3116, 2012.

2) The microdiamond detector is based on the detectors developed by the Research Group of The University of Rome "Tor Vergata". The design and performances of the detector are documented in C. Verona et al., "Spectroscopic properties and radiation damage investigation of a diamond based Schottky diode for ion-beam therapy microdosimetry", Journal of Applied Physics, vol. 118, 2015, and in C. Verona et al., "Toward the use of single crystal diamond based detector for ion-beam therapy microdosimetry", Radiation Measurements, vol. 110, 2018.

3-4-5) Both silicon microdosimeters are based on the "Bridge" microdosimeter, developed by the Centre For Medical Radiation physics, University of Wollongong, documented in chapter 7 of the PhD Thesis of D. Bolst “Silicon microdosimetry in hadron therapy using Geant4”, [https://ro.uow.edu.au/theses1/619/](https://ro.uow.edu.au/theses1/619/) . (3) contains a simplified geometry with only four sensitive volumes, (4) is a configurable array of the former, which records energy deposition separately for each sensitive volume, while (5) includes the complete design.

6) The diamond telescope is based on the detector developed by University of Rome "Tor Vergata". Its design and characterisation are documented in Cesaroni et al., "", Nucl. Instrum. Methods. Phys. Res. A, vol.947, 2019, DOI:[https://doi.org/10.1016/j.nima.2019.162744](https://doi.org/10.1016/j.nima.2019.162744) , and in C. Verona et al., "Characterisation of a monolithic ΔE-E diamond telescope detector using low energy ion microbeams", Radiation Measurements, vol. 159, 2022, DOI:[https://doi.org/10.1016/j.radmeas.2022.106875](https://doi.org/10.1016/j.radmeas.2022.106875) .

7) A sempliefied version of a Silicon Carbide (SiC) based microdosimeter developed at INFN-CT, including the 370 um thick substrate. The default size are the following: 100x100x22 um.

8) The mini tissue equivalent proportional counter (mini TEPC) developed by the INFN Laboratori Nazionali di Legnaro (A. Bianchi et al., Radiation Physics and Chemistry 202 (2023) 110567)  is implemented in the code. In particular, TEPC are considered as the reference detectors employed in experimental microdosimetry according to ICRU, 1983. In the code a preliminary geometry of a mini TEPC with 0.5 mm radius, 1 mm height cylindrical propane sensitive volume at 408 mbar pressure is included. Validation of of the calculated microdosimetric spectra with the experimental data is in progress and will be completed soon. Therefore the implemented current geometry has to be considered as a demonstrative example of a typical mini TEPC used in microdosimetry.

The type of detectors, its shape, and its position can be set via the included "geometry.mac" macro.
This macro is called in both the vis.mac and run.mac macro files, and include the following options:
- a macro command to choose the type of detector between the above (/geometrySetup/selectDetector "...")
- two macro commands to customise the width and thickness of the sensitive volumes (/geometrySetup/detectorDimension/setWidth "...", /geometrySetup/detectorDimension/setThinckness "..."). It won't take effect when using (1) and (4), as these are finalised designs
- two equivalent macro commands (/geometrySetup/detectorDimension/secondStage/...) to customise the second stage of the detector, if (6) is used
- for the SiliconArray, eight commands configure the sensor and block counts and the spacings and gaps along X and Y:
```
  /geometrySetup/siliconArray/setNumSV_X "..."
  /geometrySetup/siliconArray/setNumSV_Y "..."
  /geometrySetup/siliconArray/setNumPMMABlocksX "..."
  /geometrySetup/siliconArray/setNumPMMABlocksY "..."
  /geometrySetup/siliconArray/setSV_Xspacing "..."
  /geometrySetup/siliconArray/setSV_Yspacing "..."
  /geometrySetup/siliconArray/setBlockGapX "..."
  /geometrySetup/siliconArray/setBlockGapY "..."
```
The application checks that the sensor spacing does not cause neighbouring sensors to overlap or a FatalException will occur.
- a macro command to choose whether to place the detector in vacuum or inside a water phantom (/geometrySetup/enableWaterPhantom "true/false"). As default the command is set true in run.mac and vis.mac macro.
- a macro command for use with the water phantom to set the detector's width in water (/geometrySetup/detectorPosition/setDepth "...")
The above only take effect only if the macro command /geometrySetup/applyChanges is applied. If the user forgets to run this last command a warning is issued at runtime.

A parallel 1 mm radius circular proton beam at 60 MeV (gaussian) is simulated as default of the simulation (protonBeam.mac).
Moreover, an isotropic field of Galactic Cosmic Rays (GCR) protons is available to the users (primary.mac).
NOTE: To maximise efficiency the field has been modelled with a limiting angle to reduce redundant events.

The energy deposition of each primary and secondary particles traversing the detectors is calculated within the defined sensitive volume.

In particular in this example it is shown how to:
- model realistic experimental microdosimeters in Geant4
- customise the detector's geometry and its position at runtime via macros
- retrieve the information of secondary particles originated in the SV selected by macro and within the different SVs defined (array configuration).
- define the physics by means of a Geant4 Modular Physics List
- characterise the response of a realistic detector
- save results in an analysis ROOT or or plaintext csv file using the Geant4 analysis component.
- model a realistic isotropic field of GCRs by means of the General Particle Source
The example can be executed in multithreading mode

------------------------------------------------------------------------
## 1.Experimental set-up.

The diamond microdosimeter (default geometry) can be set either in vacuum (for space radioprotection applications) or at a user-defined depth within a water phantom (for clinical applications).
- if placing the detector in a vacuum, its centre coincides with the centre of the world volume. The world is a box with size 10 cm, filled with vacuum.
- if placing the detector in a water phantom, its centre coincides with the chosen depth inside the water phantom (default water depth=0 mm, i.e. the water phantom surface). The water phantom is a water box of width 5 cm and length equal to the detector depth + 2 cm. It's placed in a world volume filled with air having twice its size, located so that a depth equal to 0 cm corresponds to the centre of the world.

All SV structures are active.

The default radiation field is defined by means of the GeneralParticleSource in the file protonBeam.mac

-------------------------------------------------------------------------
## 2.SET-UP

A standard Geant4 example CMakeLists.txt is provided.

Setup for analysis:
By default, the example has no analysis component.

To compile and use the application with the analysis on, build the example with the following command:
```
cmake -DWITH_ANALYSIS_USE=ON -DGeant4_DIR=/path/to/Geant4_installation /path/to/exp_microdosimetry example
```

When the analysis is enables, the default output format is one compatible with ROOT
The user can switch to a plaintext csv by uncommenting the corresponding macro command in output.mac (`/analysis/useRoot false`) (by default this command is uncommented to enable production of csv files)

Two data analysis scripts are provided for use with each output format:
- for ROOT output (exp_microdosimetry.root), plot.C is provided. If the user intends to use this macro, ROOT must be installed ([http://root.cern/drupal/](http://root.cern/drupal/))
- for csv output (exp_microdosimetry_*.csv), 1_plot_distributions.py and 2_calculate_means_rbe.py (in this order). If the user intends to use these macros, Python 3 must be installed ([https://www.python.org/](https://www.python.org/))
Both scripts plot the microdosimetric spectrum resulting from the simulation, calculate the microdosimetric means, and provide one or more RBE estimates (this is just provided as an example, and the user is encouraged to look into RBE modelling himself)

------------------------------------------------------------------------
## 3.How to run the example.

- Batch mode:
```
  ./exp_microdosimetry run.mac
```

- Interative mode:
```
  ./exp_microdosimetry
```
 `vis.mac` is the default macro, executed in interactive mode.

---------------------------------------------------------------------------------
## 4. Primary radiation Field

The radiation field is defined with the General Particle Source.
Look at the macro protonBeam.mac.

If this example is used for medical applications (with a water phantom) the user is encouraged to replace this macro with one that might simulate a therapeutic beam of interest

------------------------------------------------------------------------
## 5. Simulation output

**** SEQUENTIAL MODE ***
The outputs are:
  - experimental_microdosimetry_nt_101.csv, containing:
    - one column reporting the kinetic energy of primary particles (in MeV)
  - experimental_microdosimetry_nt_102.csv, containing:
    - the deposited energy in MeV (first column), the path length in um (second column) and the copy number identifying the SV hitted by the particles (for all the microdosimeters except the Silicon array this value is set to 0)
    - an ntuple with the A, Z, and energy of the secondary particles originated within the microdosimeter SV.
  - experimental_microdosimetry_nt_104.csv
    - the deposited energy in MeV (first column), eventID (second column)
 .

**** MULTITHREAD mode ***
output files:
experimental_microdosimetry_nt_101_t0.csv
..
..
experimental_microdosimetry_nt_101_t#.csv

where # is the number of threads

when using ROOT type: source MergeFiles to merge the output of each thread in a single one
when using Python, the first script takes care of parsing and merging the ntuples

-------------------------------------------------------------------------------
## 6.Visualisation

a macro is provided ad example of visualisation:  vis.mac

For any problem or question please contact Susanna Guatelli, susanna@uow.edu.au and/or Giuliana Milluzzo, giuliana.milluzzo@ct.infn.it

-------------------------------------------------------------------------------
## 7. Analysis

Two sets of macro:
- ProcessMicro.C for ROOT output
- 1_plot_distributions.py and 2_calculate_means_rbe.py (to be executed in this order) for csv output

Each macro performs analysis of the energy deposition stored in the ntuple and performs the following microdosimetry operations:
-Bins the event by event energy deposition stored in the ntuple into a histogram (both with linear and logarithmic binning) and converts to lineal energy
-Calculates the quantities: mean lineal energy (yF), the dose mean lineal energy (yD), the quality factor (Q) using the weighting factors from the ICRP 60 report
-In addition to these quantities the macro also calculates an estimate for the RBE using the modified MK model. This model is not generally used for shielding/radiation proction but in hadron therapy, but is provided for interest.
-The Python macro also includes an RBE estimate via weight function. For more info about this RBE model, see T. Loncol et al, “Radiobiological Effectiveness of Radiation Beams with Broad
LET Spectra: Microdosimetric Analysis Using Biological Weighting Functions”, Radiation Protection Dosimetry 52.1-4, pp. 347–352, 1994
-The macro also generates the common "microdosimetric spectra" or yd(y) in a semi-log plot

When using the two-stage detector (5), no analysis script is currently included for the second stage

------------------------------------------------------------------------------
## Future developments

1) A new macro messenger will be included to allow the user to stop the simulation after a given number of recorded events, in order to have more control over the statistics of the simulation
2) A new script will be added to provide a dE-E plot for use with the telescope detector (6)
