# `src/solver/`

> **Purpose:** Coordinate physical objects, compute backends, time integration, data synchronization, and output.

## Core Contents

```text
solver
└── LSDEM
    ├── SphereDEM
    └── SPHDEM
```

- `solver`: boundaries, gravity, time, device, output schedule, and common lifecycle.
- `LSDEM`: unified materials, material-pair coefficients, level-set geometry, LS particles, LS–LS contacts, and LS–LS bonds.
- `SphereDEM`: adds spheres, sphere–sphere interactions, and sphere–LS interactions.
- `SPHDEM`: adds CPU/GPU SPH, virtual wall particles, and SPH–LS reaction forces; ordinary spheres are disabled.
- `solvers.h`: unified user include entry point.

Reusable CPU loops live in [`execution/cpu/`](../execution/cpu/README.md). SPH neighborhoods, interaction evaluation, and wall-coupling accumulators live in [`interaction/`](../interaction/README.md). Solvers own these components' lifetimes and decide when each stage runs.

## Key Rules

### Backend Selection

The solver owns one `executionMode` selected before initialization:

- `LSDEM`: `CPU` or `GPU`.
- `SphereDEM`: `CPU`, `GPU`, or `Hybrid`; `Hybrid` runs spheres on the GPU and LSParticles on the CPU.
- `SPHDEM`: `CPU`, `GPU`, or `Hybrid`; `Hybrid` runs SPH on the GPU and LSParticles on the CPU.

Each solver supplies complete CPU, GPU, and Hybrid initialization and stepping templates for the modes it supports. The selected template owns the full control flow, so physical stages and CUDA launchers do not repeat backend checks. Internal overloads use `cpu::mode`, `gpu::mode`, and `hybrid::mode` instead of backend suffixes. Every helper that processes device data receives its CUDA stream explicitly. SphereDEM Hybrid transfers the required LSParticle state for GPU sphere–LS interaction. SPHDEM Hybrid transfers averaged virtual-boundary kinematics to the GPU and returns one resultant force and torque per CPU-side LSParticle only when SPH advances.

### Lifecycle

Typical call order:

1. Add materials, configure material pairs, then add geometries, particles, and bonds.
2. Configure boundaries, gravity, time step, and output.
3. Select the solver execution mode.
4. Call `solve(numberOfSteps)`.

The first `solve()` initializes automatically. At completion, device state and interactions are synchronized to the host and `initialized()` returns to false. An unchanged next solve resumes the retained continuation; appending objects or changing model configuration invalidates it and initializes the required storage from the synchronized host state. Ordinary configuration setters that invalidate device state cannot change while initialized; explicit runtime-mutation interfaces provide a separate completed-step path.

Solver-owned containers are exposed to users only as const references. Do not directly swap, reorder, replace, or erase their elements. Add valid objects through the solver's `add...` interfaces. Insertion indices remain stable until an explicit particle-removal operation returns a new index map; application IDs are not native container indices.

`addMaterial(material{E, nu, restitution, density})` appends all new unordered
material pairs automatically, including the diagonal. Configure a standalone
`materialPair{i,j}` with stiffness/friction/damping setters and pass it to
`setMaterialPair()`. The pair table is read through `materialPairs()` and uploaded
alongside bulk materials on the solver stream. Appending materials preserves
existing pair indices and overrides. Pair changes are rejected while initialized.

Initialization checks configured nonnegative per-area stiffness for LS material combinations
that could interact, including same-material contacts. Two fixed-only LS bodies
do not impose irrelevant contact-law requirements. Sphere-sphere and sphere-LS
may instead use their Hertz-Mindlin defaults. These checks are not repeated as
full model-validation passes inside every simulation step.

Each pair has only two switches: `setLinearStiffnessEnabled()` selects all four
ordinary sphere-contact stiffnesses, and `setDampingEnabled()` selects all four
explicit dashpots. Both default to false. Disabling a group preserves its stored
values. LS per-area stiffness has no switch and must be assigned explicitly;
zero is configured, while the initial `-1` sentinel is unset.

Each DEM step uses a velocity-Verlet structure. Force assembly order is clear state → same-type contacts/bonds → cross-type contacts/bonds → user external fields. Protected virtual external-field interfaces receive a host container on CPU and the corresponding `device_type` on GPU.

### Installing a Retained Solid Initial State

A new solver may adopt a validated solid observation before its first
initialization. Insert materials, pairs, geometries and particles normally,
then use `restoreInitialSphere()` / `restoreInitialLSParticle()` with
`rigidBodyState` to install exact world kinematics and cached inverse
mass/body-local inertia. Reconnect saved Contacts and Bonds by the new
container indices; `restoreInitialContacts()` accepts the host spring state
for its explicit contact family. Restore Bond endpoint and damage state as
described in the [interaction guide](../interaction/README.md#bond-setup),
rather than generating undeformed Bonds again.

Call `prepareInitialStateRestore()` after installing this state. It is valid
only before the first initialization and with zero time/steps. The next
ordinary `initialize()`, `step()` or `solve()` uses the existing
history-neutral runtime initialization: searches and retained-system loads
are rebuilt without advancing Contact springs or Bond damage, then GPU/Hybrid
dependencies are uploaded. Subsequent ordinary particle additions and
configuration setters retain this pending refresh. Do not copy source net
forces/torques into the new first kick: they can include omitted interactions
or external fields. No source clock is restored.

This is a fresh initial-value problem with retained solid interaction memory,
not access to a previous solver's private continuation. SPH integration/source
state has a separate contract; solid restore APIs do not imply that an
arbitrary fluid observation is a checkpoint.

### Restoring Represented-time SPH Physical State

`SPHDEM::captureContinuationState()` returns an `SPHContinuationState` at the
synchronized completed DEM time. It includes unwrapped fluid coordinates,
velocity, inverse mass, density/pressure and the other physical particle
fields. Capture shares the solver's reversible observation scope and keeps
the integrated endpoint intact. The application owns its source progress.

`restoreContinuationState()` applies only to a fresh zero-time solver after
the same uniform fluid properties and actual saved populations have been
inserted. It restores the physical fields. The first initialization retains
the supplied density and flags, then rebuilds neighborhoods, virtual wall
samples, and pressure, viscous, and coupling loads on CPU, GPU or Hybrid.

This starts a new acoustic/advection interval at elapsed zero and builds
fresh search buffers from the restored population. A physical-state rebase
can change the later trajectory, especially when the saved population is a
subset. Applications own their file formats and stable source IDs.

### Explicit Runtime Mutations

These operations apply between completed steps on the thread owning the solver,
never concurrently with stepping or inside `observeCurrentState()`:

- `LSDEM::resetLSParticleVelocities(indices, resetLinear, resetAngular)` and
  `SphereDEM::resetSphereVelocities(indices, resetLinear, resetAngular)` clear
  either or both selected velocity components and return only the kinetic
  energy removed by those choices. Both switches default to `true`, preserving
  the combined reset for existing callers. They do not reset
  particle pose, Contact springs, or Bond damage. An already-zero selection is
  a no-op.
- `LSDEM::removeLSParticles(indices)` and `SphereDEM::removeSpheres(indices)`
  compact their particle family, preserving the relative order and complete
  state of survivors. The returned old-to-new index map uses `-1` for removed
  particles. Update every application-side range or native-index reference
  using that map.
- Contacts incident to removed particles are discarded. Surviving Contacts
  keep their spring state and receive remapped endpoints. Bonds incident to a
  removed particle are rejected rather than silently deleted; surviving Bonds
  keep reference geometry, damage, and remapped endpoints. Validate all affected
  families before a higher-level batch operation; these APIs are not a general
  rollback transaction.

The reset/removal methods call `prepareRuntimeMutation()` when state actually
changes. It synchronizes authoritative host data and invalidates obsolete
continuation. The next `initialize()`, `step()`, or `solve()` uses
`initializeRuntimeState()` to rebuild searches and current loads without taking
a physical step. Contact spring updates and Bond damage evolution are suppressed
during that refresh; forces themselves are reevaluated for the accepted state.
GPU and Hybrid resume from the retained host state. Every physical runtime
refresh still transfers current particle fields, Contacts, Bonds and compact
spring histories. Materials, material-pair coefficients and geometry/SDF arrays
are uploaded only after their definitions change. Expanded LS surface mappings
are reused until LS population or geometry bindings change. Diameter-band
search configuration is reused while population, fixed/movable policy,
boundary values and execution mode remain compatible. Ordinary per-step cell
hashes and forces are still refreshed.

`LSDEM::deviceTransfers()` reports successful immutable uploads, mapping/grid
configuration and dynamic state uploads over the solver's lifetime. The counts
describe completed initialization work, independent of integration steps.
Pending uploads and mapping rebuilds become reusable after successful stream
synchronization. Failed work retains the relevant dirty state for a retry.
Public definition access is const; built-in add/remove/material/restore/mode
operations invalidate their dependencies. Derived classes that edit protected
particle containers must call `invalidateLSDeviceSearch()` or
`invalidateSphereDeviceSearch()` after changing radii, fixed/movable policy or
LS geometry bindings. Position, velocity, gravity and time-step changes retain
search configuration; they still take the history-neutral physical refresh.
Disposable contact-range/history buffers may be rebuilt.

For SPH, `commitDeferredStateForMutation()` accepts the synchronized state
and resets the integration schedule and searches for the edit. Accepted
fluid particles retain their indices. Existing LS
owners retain their local virtual-wall samples; only new owners are sampled once
fluid is available. Removal keeps surviving samples in order and remaps their
owner indices. Initialization refreshes world geometry, coupling references,
boundary volumes, current loads and CPU/CUDA search storage. A legal explicit change
to SPH spacing or smoothing length invalidates the sampling. An unchanged
continuation or a mere observation must not call this mutation path.
Object lifetime policies and stopping criteria belong to applications, not to
these generic core interfaces.

### SPH Time Integration

`SPHDEM::setSPHProperties(spacing, smoothingLength, referenceDensity, dynamicViscosity)` configures uniform discretization and fluid properties shared by all SPH particles. Individual `SPHParticle` objects contain only dynamic state.

The solver groups its state by stage and lifetime.

| Internal type | Responsibility |
| --- | --- |
| `Fluid` | Groups the fluid particle container `particles_` with the validated uniform settings `properties_`. `FluidProperties` derives constants and current stage parameters. |
| `TimeInterval` | Stability limit, quantized duration and integer interval; reused for acoustic and advection steps. |
| `StepState` | Stability intervals, reduced fluid statistics and the active acoustic and advection progress. |
| `FluidNeighborhood` | CPU fluid and wall neighbor rows, CUDA fluid and wall grids, and the reference positions for search reuse. |
| `virtualParticleCoupling` | Owner ranges, per-owner Contact/Bond and hydraulic loads, and on-demand host motion sums for moving virtual particles. |
| `OutputSnapshot` | Reversible host fluid and wall buffers for a synchronized observation or solve completion. |

`StepState::resetProgress()` resets interval and stability progress. Acoustic
start values need no separate array because output uses integrated endpoints.

CPU and GPU collect statistics independently and share acoustic-limit
checking, time quantization, search-buffer calculation and advection-phase
advancement. Each reduction validates density and computed fields immediately.
The solver carries only the maximum fluid speed and acceleration into later
stages. Both backends use the same interaction stage parameters.

The CUDA uniform grid checks the dimensions and total cell count against its
integer index range before allocating search storage. An empty fluid or
boundary grid uses a single sentinel cell. Use a smaller search domain or
coarser particle spacing if a populated grid exceeds the index range.

An error during an SPH integration step leaves the last completed time in
place. Subsequent stepping and synchronized observations reject the failed
solver instance. To continue a failed run, initialize a new solver from
valid input or a previously accepted State.

The current acoustic interval retains its own integer length because the stability calculation may already have selected a different length for the next interval. Its completed DEM-step count, remaining substeps, and physical duration are derived from the current interval's two counters and the DEM step. A second fluid clock and initialized-population caches are unnecessary: new fluid intervals start only when the solid clock reaches the preceding acoustic endpoint, and changed models use normal initialization. CPU and Hybrid share host-solid advancement and force assembly; device SPH stages consume the common interaction-parameter record.

Source preparation precedes fluid integration. Free-surface classification
stays fixed during a DKD interval. The acoustic time step is an integer
multiple of the DEM time step, with a minimum of one step. Stability limits,
the proposed synchronization bound and source transitions can shorten the
next accepted interval. Initialization rejects a DEM step that exceeds the
acoustic or advection/viscous limit.

At each advection start, `SPHDEM` refreshes the applicable boundary and source
state, builds the fluid and virtual-wall search, classifies the free surface,
reinitializes density, and stores the viscous prior force. It uses this newly
built search for the first density half-step. At the other acoustic starts,
it checks fluid displacement and includes wall displacement when the boundary
can move. Both DKD half drifts check fluid displacement only because wall
positions hold throughout each acoustic step.

The search skin comes from maximum fluid and wall velocities and accelerations.
Stationary walls supply zero speed and acceleration through the existing
static-boundary classification. Moving walls use their measured bounds.
The displacement limit is half the skin. An exhausted limit, invalid
references or changed population rebuild the search and capture new references.
This preserves density, viscous prior force and the advection phase.

SPH retains its drift-kick-drift (DKD) position/velocity update and two density half-steps. DEM retains kick-drift-kick (KDK). At a common acoustic boundary, the solver refreshes virtual-wall geometry from the current solid pose, uses completed-interval average wall velocity/acceleration (instantaneous kinematics at startup), and advances the fluid over `H = N * DEM_dt` first. The resulting pressure and viscous reaction force and world torque replace only the old hydraulic part of each solid's cached load, before the first solid half kick. DEM then takes `N` ordinary KDK substeps with this same hydraulic load; contacts, bonds, gravity, and external fields retain their normal DEM schedule. No endpoint velocity or angular-velocity impulse correction is applied. This is explicit partitioned coupling, not a claim of exact energy conservation, unconditional added-mass stability, or global second-order accuracy.

### Optional SPH Periodic Neighbors

`SPHDEM::setSPHPeriodicDomain(const math::periodicDomain&)` enables selected
axes for fluid/fluid and fluid/virtual-wall interactions on CPU, GPU and Hybrid.
The default domain disables every axis, preserving ordinary behavior. For example,
after configuring the usual SPH properties:

```cpp
fundem::math::periodicDomain periodic;
periodic.minimum_ = {0.0, 0.0, 0.0};
periodic.length_ = {1.0, 1.0, 1.0};
periodic.periodicAxes_[0] = true;
periodic.periodicAxes_[1] = true;
solver.setSPHPeriodicDomain(periodic);
```

Each enabled period L must have finite valid bounds and satisfy `4h < L`,
where h is the smoothing length: physical support `2h` is strictly less than
half a period. Both this setter and `setSPHProperties()` enforce that condition.
Changing the domain invalidates deferred continuation/search state and is
rejected while `initialized()` is true. Setting an identical value is a no-op,
including while initialized. Apply actual changes at the ordinary synchronized
lifecycle boundary, not concurrently with a running stage.

The API configures SPH neighbor images. Integrated states and synchronized
output keep continuous physical coordinates. For wrapped display or file coordinates,
apply wrapping to a detached output copy. A boundary adapter supplies any
periodic solid contact or Bond policy. All device grid/interaction helpers
use the caller's stream; the public setter configures metadata, not device work.

### Output

After `setOutputDirectory()` and `setOutputStepInterval()`, each output frame reports the calculated step count, frame index, physical time, and device memory usage. VTU output is binary by default; use `setVTUOutputFormat(vtuFormat::ascii)` for ASCII.

Core solvers enable VTU files by default. `setVTUOutputEnabled(false)` suppresses all particle and interaction VTU files without changing synchronization, frame indices, output cadence, selected optional fields, or `energy.dat`. Re-enable it to emit the normal default fields plus the retained optional selections. A graphical frontend may use `observeCurrentState()` for its own result format without enabling core VTU output; that frontend's file policy is not a core-library default.

- Sphere defaults: position, radius, and velocity.
- Movable LS-particle defaults: surface-node position and velocity. Fixed LS particles are written separately as `fixedLSParticle`; distance to center is optional.
- SPH defaults: position, velocity, mass, and density.
- Contact/bond defaults: point and normal.
- `energy.dat`: solid-particle kinetic, gravitational, contact, and bond energy. SPH-fluid energy is intentionally excluded.

Select additional fields through `setSphereVTUFields()`, `setLSParticleVTUFields()`, `setSPHParticleVTUFields()`, `setContactVTUFields()`, and `setBondVTUFields()`.

## Extension Guide

- Keep backend decisions at solver stages instead of repeating them inside launchers.
- Extend the physical hierarchy for new particle systems instead of creating separate CPU and GPU solver files.
- Implement user external fields through the protected virtual interfaces: host containers for CPU and `device_type` for GPU.
- Preserve force assembly order: clear → internal interactions → cross-type interactions → user external fields.

## Solver Ownership

| Solver layer | Added persistent resources |
| --- | --- |
| `solver` | Domain, gravity, base time step, execution mode, device/stream state, counters, and output configuration |
| `LSDEM` | Materials, geometry, LS particles, LS interactions, CPU search, and LS spatial grid |
| `SphereDEM` | Sphere particles, sphere interactions, sphere-LS interactions, CPU search, and sphere grid |
| `SPHDEM` | SPH particles, virtual boundary particles, unified neighborhood storage, and virtual-particle coupling |

The hierarchy shares construction and output interfaces through inheritance but keeps particle-specific work in the derived layer. `SphereDEM` and `SPHDEM` are alternative extensions of `LSDEM`; a single solver never contains both ordinary spheres and SPH fluid.

## Execution-Mode Data Ownership

| Solver/mode | Host-calculated state | Device-calculated state | Cross-boundary data |
| --- | --- | --- | --- |
| `LSDEM::CPU` | LS motion, contacts, bonds | None | None |
| `LSDEM::GPU` | User setup/output | LS motion, contacts, bonds | Final LS/contact/bond state |
| `SphereDEM::CPU` | All sphere and LS work | None | None |
| `SphereDEM::GPU` | User setup/output | All sphere and LS work | Final state and interactions |
| `SphereDEM::Hybrid` | LS motion and LS-LS work | Sphere motion, sphere-sphere, sphere-LS | Required LS state and resulting LS loads |
| `SPHDEM::CPU` | LS and SPH work | None | None |
| `SPHDEM::GPU` | User setup/output | LS and SPH work | Final solid/fluid state |
| `SPHDEM::Hybrid` | LS motion and LS-LS work | SPH and fluid-wall work | Averaged virtual-boundary kinematics and owner loads |

Backend tags on containers describe where calculation occurs; they do not by themselves allocate memory. Initialization performs the copies and allocations required by the selected complete solver template.

## Lifecycle State Machine

```text
construction/reconfiguration
    -> initialize on demand
    -> initialized stepping phase
    -> synchronized solve completion and host observation
    -> construction/reconfiguration allowed again
```

`solve(n)` returns with synchronized host-visible state. `step()` leaves the
solver initialized at a common-time boundary so repeated manual stepping
avoids reinitialization. `step(bound)` permits an active multirate interval
within the supplied bound. While initialized, ordinary setters that affect
container sizes, mode selection, time integration or device state are
rejected. Explicit reset and removal use the synchronized runtime-mutation
path above.

Repeated `solve()` calls preserve time, total step count, frame count, valid contact history, and existing objects. Appending objects or changing prescribed LS motion invalidates deferred integration state so the next initialization rebuilds working storage from the current host objects.

## Force Assembly Order

`LSDEM` clears force and torque, assembles contacts and bonds, then calls its
external-load hook before the second velocity half-kick. `SphereDEM` adds its
sphere and mixed sphere–LS interactions before the external-load hook.

`SPHDEM` assembles the second half-kick load in this order:

```text
clear solid force and torque
    -> LS contacts and bonds
    -> save the per-body Contact/Bond force and torque
    -> compose the saved loads and held fluid force and torque
    -> addLSParticleExternalForceAndTorque (evaluate and add external loads)
    -> finalizeLSParticleLoads (damping and constraints)
    -> second velocity half-kick
```

CPU and Hybrid save the Contact/Bond wrench and compose the held fluid load
in the same per-owner traversal. GPU does the same in one CUDA launch.
An acoustic refresh updates the held fluid load and recomposes it with the
saved Contact/Bond wrench before the first half-kick. The external hook and
finalizer then run again on that fresh total. Keep history updates outside
the external hook, which can evaluate loads twice at the same solid time.
Contact and Bond histories advance with ordinary DEM assembly. The host
external hook receives the mutable particle container on CPU and Hybrid. The
GPU hook receives a device view and the solver stream. The finalizer receives
the execution tag and, in its GPU overload, the solver stream.

## SPH Stage Coordination

`SPHDEM` owns `FluidNeighborhood` for the search structures and their
reuse checks. The first host search allocates compressed fluid and wall
neighbor rows. CUDA stages query the neighborhood's two device grids.
CPU stages are independent functions and receive the neighborhood where
they need candidates. Backend stages share the physical parameters in
`interaction/sphInteraction.h`.

The solver owns uniform SPH configuration, time-step selection, advection/acoustic stage ordering, and snapshot restoration. It passes current values to the interaction components for each stage and decides when a neighborhood must be rebuilt. The components do not advance the solver clock or choose an output schedule.

CPU, GPU, and Hybrid share one acoustic stage sequence. The fluid uses DKD
and evaluates pressure and the corresponding boundary reaction once per
acoustic step. The solver overwrites the per-owner fluid force and world-frame
torque at the start of each interval. Both KDK half kicks of every solid
substep use the held fluid reaction. The load assembly above applies external
loads and finalizes the total at the acoustic start and each ordinary solid
force stage. Host interaction stages and CUDA kernels share the formulas
in `execution/sphFunctions.h`.

CPU and Hybrid allocate wall velocity and acceleration sums on the first
moving-boundary sample. Startup reads instantaneous kinematics. The solver
retains the sums between acoustic intervals and releases their storage on
boundary initialization. The held hydraulic load uses separate per-owner
storage.

Applications may override three optional stage hooks.

| Hook | Responsibility |
| --- | --- |
| `prepareSPHSources(time, plannedSteps)` | Append particles on the host at the acoustic start and return a positive step count within the already bounded plan. Preserve the existing particle prefix. The solver checks the new count and bound, uploads the new tail in CUDA modes, and refreshes its search caches. |
| `prescribedLSMotionMask()` | Return an empty mask or one entry per LS owner in current solver order. A nonzero entry means that owner follows prescribed kinematics for boundary sampling. The solver refreshes the mask when initializing or rebuilding runtime state. |
| `applySPHParticleConstraints()` | Apply host or device constraints at the acoustic start, after the velocity kick, and at the acoustic endpoint. Fresh initialization applies host constraints before initializing thermodynamic fields. The host variant also updates the temporary visible state during observation. Advance application source bookkeeping only when `acceptedStart` is true. |
| `updateSPHBoundary()` | Update effective virtual-wall quadrature and report whether advection needs preparation. The host variant receives `initializing=true` after local virtual-particle preparation and `false` during observations. Acoustic starts update moving virtual particles before invoking the active backend hook. |

The default hooks leave the source, constraint and wall fields alone. The
derived application owns its source bookkeeping across observations and
fresh-solver restores.

## SPH Synchronized Observations and Continuation

At an acoustic start, the solver advances fluid over the accepted interval
and holds the resulting reaction while the solids catch up. A known frame
or run limit bounds that interval before fluid integration begins. Plain
`step()` sets a one-DEM-step bound. `solve(n)` sets bounds at native
output steps and at the end of its requested step count.

An explicit `step(bound)` advances one DEM step. The positive bound includes
that step and must cover any remaining steps in an active interval.
`stepsUntilSynchronized()` reports the remaining steps in the interval.
At zero, `observeCurrentState()`, `writeOutput()`, `solve(0)` and runtime
mutation can use the integrated common-time state. Between synchronized
endpoints, the gated operations reject the request before publishing
or changing state.

A synchronized observation evaluates source fields at the represented time
and projects the current virtual-wall geometry. CPU and Hybrid expose the
average boundary acceleration from the just-completed solid interval.
GPU observations use the device sums and current body state. Hybrid
downloads the wall force, viscous prior force and effective volume, while
host wall kinematics and the previous virtual-particle velocity remain authoritative.
Temporary host data are restored even if an observer throws.

An interactive caller supplies the next output, run or physical-edit
boundary before opening each interval. If an unexpected pause requests
synchronization, the caller can finish the outstanding solid steps and
report the actual stop time. With unchanged settings, inspection at an
already scheduled endpoint adds no integration. Different bounds,
including different output cadences, can change the accepted integration
steps and trajectory.

In-process continuation keeps the accepted endpoint, advection progress,
held loads and searches. Restoring a saved physical state into a fresh
solver rebuilds those working values at elapsed zero.

## Extension Checklist

1. Decide which solver layer owns the new particle type or coupling.
2. Add one full stage for every supported execution mode rather than scattering backend checks.
3. Keep device helpers stream-explicit.
4. Define exactly which data crosses the boundary in Hybrid mode.
5. Preserve insertion indices outside explicit compaction, and propagate removal maps while retaining solve/history rules.
6. Add output defaults, memory accounting, and at least one invariant test.
7. Update this README and the User Guide when the public workflow changes.
