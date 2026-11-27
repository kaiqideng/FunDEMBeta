# SPH State, Coupling, and Search Corrections

FunDEM advances SPH with drift-kick-drift (DKD) and solids with
kick-drift-kick (KDK). These sections describe how the solver schedules
coupling, preserves boundary samples, and exposes common-time observations.

| Type | Responsibility |
| --- | --- |
| [`SPHDEM`](../src/solver/SPHDEM.h) | Owns fluid settings, the multirate clock, LS–SPH coupling and observation storage. |
| [`SPHParticle`](../src/particle/SPHParticle.h) | Holds one fluid particle's kinematics, thermodynamic fields and constraint flags. |
| [`virtualParticle`](../src/particle/virtualParticle.h) | Holds one owner-local wall quadrature sample, its current kinematics and sample force. |
| [`sphInteraction.h`](../src/interaction/sphInteraction.h) | Defines the shared stage inputs, search validity, per-owner loads, CPU interaction stages and wall sampling. |

## 1. One current-time observation scope

Affected code: `solver::observeCurrentState`, `solver::writeOutput`, and the SPH output-snapshot hooks in `src/solver/SPHDEM.cpp`.

An SPH acoustic interval spans `N` DEM steps. The fluid advances first to the
acoustic endpoint, and solids reach it through `N` ordinary substeps. An
observer presents the fluid at the public DEM time during those substeps.

`observeCurrentState(callback)` provides one common-time host view for scientific output and viewport data. Nested output reuses that view. On exit, including callback exceptions, leading host buffers are restored without changing the numerical continuation. Reentrant `step`, `solve`, and `initialize` are rejected during an observation. The callback receives a const solver; mutating it through a separately captured alias is outside the observer contract.

The compact acoustic-start record contains only position, velocity and
density on both host and device. For an observation inside an interval,
the solver uses these start values and the integrated endpoint:

- the DKD quadratic from stored endpoint positions and velocities: `x(s) = (1-s)*x0 + s*x1 - 0.5*H*s*(1-s)*(v1-v0)` for interval fraction `s`;
- linear velocity and density interpolation, with pressure recomputed from the equation of state;
- the acoustic-interval free-surface classification and the mean density
  rate calculated from the two endpoint densities;
- particle constraints evaluated at the visible time and virtual-boundary geometry rebuilt from the actual solid pose;
- current rigid-point velocity and the average acceleration from completed
  DEM samples in the active interval. At startup the solver uses instantaneous
  kinematics.

The position interpolant recovers constant-acceleration DKD motion and
matches both stored positions. Interior output approximates the interacting
fluid at the requested time. Observations at common endpoints use the
committed solution. Force evaluation, interaction history, search state,
advection phase and device storage remain independent of output frequency.

When `solve()` returns, the synchronized host view remains available and the
solver retains the leading endpoint for continuation. An unchanged solver
resumes the remaining DEM substeps. A physical configuration change or
appended population starts a new interval from the represented state.

`captureContinuationState()` exports the represented time, fluid particle
values. Prepare a fresh solver with its fluid settings, geometry, solids
and a matching fluid population before calling `restoreContinuationState()`.
The solver accepts the recorded fields at elapsed time zero and rebuilds
the search and coupling plan. The application retains its own source
state as needed. An unchanged in-process
resume preserves the original acoustic phase and private endpoint.

## 2. A common held-load convention

Affected code: `src/interaction/sphInteraction.h`, `src/interaction/sphInteraction.cpp`, and CUDA owner-load collection and composition.

CPU, GPU, and Hybrid hold the newly evaluated world force **and world torque** in a per-LS-body array throughout the following solid interval. The fluid reaction is summed from the virtual wall samples once per acoustic interval, using each sample's lever arm at evaluation time.

`LSBoundaryLoads` pairs two `Wrench` values per LS owner: the base load and
the hydraulic load. Each wrench holds force and world-frame torque. Every solid force assembly clears the
body accumulators, evaluates Contact and Bond contributions, and adds
independent external loads through `addLSParticleExternalForceAndTorque()`.
The solver saves that base, adds the held fluid terms and calls
`finalizeLSParticleLoads()` for load-dependent forces and constraints.
At an acoustic boundary, the new pressure and cached viscous reactions
replace the fluid fields. The solver recomposes the total and calls the
finalizer before the first solid half kick. Contact and Bond histories
continue on the solid schedule. Gravity enters integration separately.

| Mode | Wall reaction reduction | Acoustic-start storage |
| --- | --- | --- |
| CPU | The host sums each owner's contiguous sample range. | The host copies the three start fields. |
| GPU | Device kernels sum the sample forces and their moments about each owner. | The solver stream copies the three fields device to device. |
| Hybrid | Host boundary kinematics are uploaded when needed. Sample forces return to the host, which reduces the owners' loads. | The solver stream copies the three fields device to device. |

The owner load buffer holds the reduced torque. Each wall sample keeps
the reaction force used to form the moment.

## 3. Complete, consistently timed wall kinematics

Affected code: SPHDEM `advanceCPU`, `advanceGPU`, `advanceHybrid`, and virtual-boundary kinematics sampling.

At an acoustic boundary, prescribed-motion preparation runs before fluid evaluation. Virtual geometry is then refreshed from the current solid position and orientation. Boundary velocity and acceleration use averages accumulated over the preceding completed solid interval; startup uses instantaneous kinematics because no completed interval exists. This is an explicit, lagged boundary treatment, not a jointly implicit or exact midpoint fluid-solid solve.

For unconstrained finite-mass solids, new kinematic samples are taken at each solid substep's left endpoint, after the new hydraulic interval load has been installed and before the first velocity kick or force clearing. The sampled total includes contact, fluid, and external contributions. The additive external-force hook runs before the base is saved. The load finalizer runs after composition, providing the combined load to load-dependent forces and constraints. Continuously prescribed motion and infinite-mass motion use differences of sampled world velocities. Before a first velocity difference is available, a prescribed owner supplies the centripetal term from its angular velocity. This classification applies to individual LS owners and preserves their solid mass, inertia, and hydraulic reaction.

## 4. Hydraulic impulse over one acoustic interval

Affected code: SPHDEM `beginSPHInterval`, the shared `advanceSPH` stage sequence, the solid KDK advance, and boundary force and torque accumulation.

Let `H = N * delta_t` and let `F` be the fluid reaction collected from that leading SPH interval. Both solid velocity half kicks of every substep use that same hydraulic force:

```text
fluid: DKD over H, collecting pressure and viscous wall reaction F
solid: N * [K(delta_t/2, F), D(delta_t), K(delta_t/2, F)]
I_solid = N * delta_t * F = H * F.
```

The fluid kick applies the opposite linear reaction. Solid integration
accounts for the hydraulic impulse within its normal half kicks, including
the corresponding torque. The equation describes the hydraulic contribution
for unconstrained solids. Energy and angular momentum conservation,
global accuracy and added-mass stability require separate analysis.

## 5. Retain computed-invalid-state information

Affected code: host density-rate assignment, CUDA density-rate kernel, and existing state-statistics reductions.

The public particle setter continues to reject invalid user input. Internal computed density rates are written to the same field used by the device path instead of silently falling back to a previous finite value. Once a computed rate is nonfinite it remains latched until initialization, so a later finite split stage or particle constraint cannot conceal the earlier failure.

The existing end-of-acoustic-step statistics also inspect density rate, pressure, and position. No full `isValid()` pass was added inside neighbor interactions. Emergency density limits remain a last-resort numerical bound, not a substitute for reporting invalid calculations.

## 6. Reuse neighbors only while their displacement allowance is valid

Affected code: `src/interaction/sphInteraction.h`, `src/interaction/sphInteraction.cpp`,
the CUDA displacement reduction, and the SPH advection and acoustic stages.

`FluidNeighborhood` owns the CPU neighbor rows, the CUDA fluid and wall
grids, and their build reference positions. Each advection interval builds the
search after updating the boundary pose and applying source constraints. Its
first density half-step uses the fresh search directly. Other acoustic starts
check fluid positions and include the wall positions when the boundary can
move. After each DKD half drift, only fluid positions need a displacement
check. Wall positions stay fixed through both half drifts and have already
met the bound when the acoustic step began.

The solver compares actual displacement to half the search skin. Keeping each
member of a pair within half the skin bounds their relative displacement by
the full skin. Invalid references, population changes, or an exhausted skin
trigger a rebuild. Displacement checks still reject nonfinite coordinates.
A search-only rebuild preserves density,
viscous prior force and the advection phase. Physical kernel support remains
`2h`. CPU uses a parallel reduction and CUDA reduces on the supplied stream.
Reported device memory includes both grids and their saved reference positions.

## 7. Safe intervals and application-defined SPH sources

The solver caps acoustic and advection interval ratios to positive values
representable as `int`. The cap preserves the computed stability limit.
A relative tolerance compares the DEM time step and stability limits, including
at very small acoustic time scales.

`prepareSPHSources(time, plannedSteps)` lets a derived solver append particles
and shorten the next interval to a source transition. Preserve the existing
particle prefix. The solver checks that the count did not shrink and that
the step count stays within the acoustic plan.
Insertion precedes the acoustic-start snapshot. CUDA storage preserves the
integrated prefix and initializes the new tail on the solver stream.

Host and device `applySPHParticleConstraints()` hooks evaluate constraints at
the acoustic start, after the kick, and at the acoustic endpoint. Host
observation applies the constraint again at the visible time in a temporary
host view. Only the acoustic start sets `acceptedStart=true` for source
bookkeeping. Constrained particles interact with neighbors, and the density
stages skip their own density updates.

The host and device `updateSPHBoundary()` hooks let applications change
effective wall quadrature. Reporting a change restarts advection preparation,
including viscous prior force. The solver then overwrites the per-owner
hydraulic wrench with the reaction from the updated quadrature.

## 8. Optional minimum-image SPH neighbors

Affected code: `math/PeriodicDomain.h`, `execution/sphFunctions.h`,
CPU `interaction/sphInteraction.cpp`, CUDA `spatialGridKernel.*` and
`sphInteractionKernel.*`, and the `SPHDEM::setSPHPeriodicDomain()` API.

An optional `math::periodicDomain` enables individual Cartesian directions for
fluid/fluid and fluid/virtual-wall interactions in CPU, GPU, and Hybrid modes.
It defaults to all directions disabled. Enabled lengths and bounds must be
finite and valid, and the physical support must satisfy `4h < L` in every
periodic direction. Both SPH-property setup and the domain setter enforce that
condition. The setter rejects changes while initialized, but an identical value
is a no-op. A real change invalidates retained continuation and search state.

Search hashes use wrapped cell coordinates, but physical integration and
acoustic snapshots retain continuous real coordinates. Free-surface, density,
pressure, and viscous terms use minimum-image separations. Shared bounded cell
queries avoid duplicate particle visits when the search skin spans an entire
periodic direction. Wall forces return to the original LS owner with its
physical torque arm. Applications supply their own periodic solid policy.
Device grids, copies, and interaction launchers use the caller's stream.

## 9. Library observations versus application result storage

FunDEMBeta exposes `observeCurrentState()` and the core VTU/DAT output path. A
workbench can build its own frame archive, playback cache, or export format on
top of that observation interface; those formats and UI settings are not
implemented or versioned by this library. In particular, a visible-state frame
must not be described as a complete hidden multirate restart checkpoint unless
the application actually serializes the leading endpoint, interval counters,
held loads, source ownership, and search phase described in section 1.

Refer to the application's current user documentation for its storage limits,
cleanup policy, and supported reload behavior, rather than using historical
workbench-version notes as a core-library contract.

## 10. Explicit completed-step state changes

Affected code: `solver::prepareRuntimeMutation()`,
`SPHDEM::commitDeferredStateForMutation()`,
`SPHDEM::initializeRuntimeState()`, and the solid reset/removal interfaces.

This is distinct from a reversible observation or an unchanged continuation.
The caller must stop between completed steps on the solver's owning thread.
Before a physical runtime edit, `prepareRuntimeMutation()` synchronizes the
current host state. For SPH, the mutation hook accepts the represented
common-time fluid state and discards the now-incompatible leading acoustic
endpoint. It invalidates interval and search caches while retaining the
accepted particle population and current solver time. The application owns its
source schedule throughout runtime edits.

`resetLSParticleVelocities(indices, resetLinear, resetAngular)` changes only the
selected velocity components; both switches default to `true`. The sphere
counterpart, `resetSphereVelocities()`, has the same contract. Each returns
only the kinetic energy removed by the selected reset.
`removeLSParticles()` compacts solids and returns an old-to-new particle map.
Incident Contacts are removed, retained Contacts keep their springs, and any
Bond referencing a removed solid is rejected. Neither operation deletes SPH
fluid particles. Their lifetime policy is outside this library.

The next initialization preserves accepted virtual-wall samples for existing LS
owners: local position, local normal and sample order remain fixed. Only new
owners receive new samples. Sampling waits until the fluid container is nonempty;
new owners use its current first particle as the world-lattice anchor. Movement
of that anchor affects new sampling only. LS removal retains surviving samples
in order and remaps owner indices. A legal explicit spacing or smoothing-length
change invalidates the old discretization before the next initialization.

World positions and normals are refreshed from each current rigid owner pose.
The boundary hook updates active sample volumes during initialization.
CPU and Hybrid allocate storage for per-sample motion averages when the
first moving-boundary sample is accumulated. Instantaneous preparation
uses the owner state directly. Initialization releases the motion sums
independently of the per-owner force and torque fields.
The solver refreshes owner mappings, SPH neighborhoods, coupling references and
current forces. Contact history is held fixed and Bond damage evolution is
disabled during the zero-history-time force refresh. GPU/Hybrid upload the
accepted host samples and fluid state and rebuild their required search storage;
this infrequent refresh includes host reduction/assembly. The new acoustic plan
starts at the represented time. Generic cache preparation belongs here; event
definitions, convergence thresholds and archive timelines belong to applications.

These operations intentionally alter the physical state or model. They are not
claimed to reproduce an uninterrupted unmodified trajectory. An unchanged
pause/resume continues to use the private-endpoint restoration described in
section 1 and must not take this mutation path merely to inspect state.

## Focused verification

The regression suites cover:

- `SPHCPUStateTest` / `SPHStateTest`: analytic current-time positions, nested and throwing observers, output/acoustic misalignment, and continuation across advection intervals;
- `SPHCouplingTest`: held torque under rotation, changing-load reaction impulse with a known external-force budget, first-half-kick installation, complete wall kinematics, and non-mutating observations;
- `SPHRobustnessTest`: invalid-rate latching, approaching particles crossing cells, boundary displacement, and extreme interval conversion.

The CTest targets include `FunDEM.SPHState.CPU`, `FunDEM.SPHCoupling` and
`FunDEM.SPHRobustness`. CUDA-enabled builds also register `FunDEM.SPHState` and
`FunDEM.SPHRobustness.GPU`. The coupling fixture exercises GPU and Hybrid where
CUDA is enabled. [Core test registration](../src/tests/CMakeLists.txt)

The September review verified its earlier CPU/CUDA corrections. Those historical
results are not evidence that a later coupling change has been tested: the
focused suites must be run for the actual CPU, GPU, and Hybrid builds being
delivered. Packaging also requires checks on the actual supported delivery
platform. Tiny regression tests are not substitutes for full hydrostatic,
impact-force, periodic-flow, or long-duration FSI convergence studies.

## Deliberately unchanged model choices

Density reinitialization still uses `max(rho_sum, rho0)`, matching the SPHinXsys FreeSurface scalar update at [commit 5dec24e](https://github.com/Xiangyu-Hu/SPHinXsys/blob/5dec24e4731e5ad8e45cc7f7191cda19871f410f/src/shared/particle_dynamics/fluid_dynamics/density_summation.hpp#L29-L32). Older paper variants and the NearFreeStream branch are different choices, not automatic replacements.

No unverified gradient-correction or particle-shifting model was enabled. The methodological references remain the [dual-criteria paper](https://arxiv.org/abs/1905.12302) and [multi-resolution FSI paper](https://arxiv.org/abs/1911.13255). Constrained particles contribute to neighbor interactions and skip their own density evolution.
