\page ExamplevolumeTreeVisitors Example volumeTreeVisitors

This example demonstrates the new Geant4 capabilities for traversing a volume
tree and visiting its touchable instances. Visitors can inspect the geometry,
summarize how logical volumes are used, or collect the instances of a selected
volume without implementing their own recursive traversal.

## Geometry visitors

The example demonstrates two kinds of traversal:

- `G4VolumeTreeWalker` traverses the volume hierarchy using callbacks defined by
  `G4VVolumeVisitor`. For replicated and parameterised volumes, the common
  daughter structure is traversed once rather than separately for every copy.
- `G4TouchableWalker` visits individual physical instances using callbacks
  defined by `G4VTouchableVisitor`. Replica and parameterised copies are visited
  individually, with their navigation histories.

During detector construction, `G4VolumeTreeReporter` prints the geometry tree.
A second traversal uses `G4LogicalVolumeUsageVisitor` to report which logical
volumes are used in placements, replicas or parameterised volumes.

The construction code also demonstrates how to identify logical volumes used
in replicas or parameterised volumes and mark their material as mutable using
`MarkMaterialMutable()`. Geant4 already performs the required marking
internally; this code illustrates the query and marking mechanism. The geometry
provided in this example uses placements only.

At the beginning of the initial runs, the run action uses `G4TouchableCollector`
with `G4TouchableWalker` to find all instances of the target logical volume and
each chamber logical volume. It prints the matching volumes, copy numbers,
history depths, solids and materials.

## Detector and simulation

The detector consists of a lead target followed by five xenon tracking chambers
of increasing radius, inside an air-filled tracker and world. Each chamber has
its own logical volume and is placed individually.

The physics list is `FTFP_BERT`, with `G4StepLimiterPhysics` added. The default
primary is a 3 GeV proton travelling along the positive z axis, starting just
inside the upstream world boundary. Particle type, energy and direction can be
changed with the standard `/gun/` commands.

The tracking chambers are sensitive detectors. A hit is recorded for each step
with nonzero energy deposition, storing the track identifier, chamber copy
number, deposited energy and step-end position. Event summaries report hit
counts and, when available, stored trajectory counts.

## Application commands

| Command | Purpose |
|---------|---------|
| `/VVT/det/setTargetMaterial material` | Select the target material by its NIST name. |
| `/VVT/det/setChamberMaterial material` | Select the material for all tracking chambers. |
| `/VVT/det/stepMax length unit` | Change the maximum step length in the tracker logical volume after initialization. |

The material commands are available before initialization and between runs.
For example, `run1.mac` changes the target to `G4_WATER` and the chambers to
`G4_Ar`. A uniform magnetic field can be configured with the standard
`/globalField/` commands; the default field is zero.

## How to run

Run from the build directory so that the supplied macros can be found.

For an interactive session with visualization:

```
% ./volumeTreeVisitors
Idle> /run/beamOn 1
Idle> exit
```

The application executes `init_vis.mac`, which initializes the kernel and
executes `vis.mac`. In a graphical UI session, it also executes `gui.mac`.

For batch execution:

```
% ./volumeTreeVisitors run1.mac
% ./volumeTreeVisitors volumeTreeVisitors.in
```

## Supplied macros

- `run1.mac`: Runs three single-event runs with the default proton beam,
  changing the target and chamber materials before the final run.
- `run2.mac`: Runs 500 events with the default configuration.
- `volumeTreeVisitors.in`: Runs 100 events with 200 MeV positrons, 100 events
  with 1 TeV positive muons, and one geantino event with tracking output.
- `init_vis.mac`: Initializes the interactive session and loads `vis.mac`.
- `vis.mac`: Configures geometry, trajectory and hit visualization.
- `gui.mac`: Configures menus and controls for a graphical UI session.

The visitor reports are printed during geometry initialization and at the
beginning of the initial runs, independently of the event tracking verbosity.
